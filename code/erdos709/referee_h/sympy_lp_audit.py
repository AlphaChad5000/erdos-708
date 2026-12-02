"""
Audit of sympy.solvers.simplex (sympy 1.14.0) on the cone-feasibility LPs of this problem.

For random triple systems T, decide "exists gaps g >= 1 with all equations of T" by
  (1) hsearch DD, (2) method_b exact simplex (Bland), (3) sympy lpmin with symbolic constraints.
Each sympy call runs in a worker process with a time limit (it can hang).  When sympy claims
feasibility, its returned point is substituted back and checked exactly.
Usage: python sympy_lp_audit.py K SAMPLES [TIMEOUT_S]
"""
import sys, random, json, time
import multiprocessing as mp


def sympy_decide(T, k):
    from sympy import symbols, Eq, Rational
    from sympy.solvers.simplex import lpmin, InfeasibleLPError
    g = symbols('g0:%d' % (k - 1))
    x = [0]
    for gi in g:
        x.append(x[-1] + gi)
    cons = [Eq(x[i] + x[l] - 2 * x[j], 0) for (i, j, l) in T] + [gi >= 1 for gi in g]
    try:
        val, sol = lpmin(g[0], cons)
    except InfeasibleLPError:
        return ('infeasible', None)
    pt = [sol.get(gi, 0) for gi in g]
    xs = [0]
    for v in pt:
        xs.append(xs[-1] + v)
    valid = all(v >= 1 for v in pt) and all(xs[i] + xs[l] - 2 * xs[j] == 0 for (i, j, l) in T)
    return ('feasible', [str(v) for v in pt], valid)


def main():
    import hsearch, lp_crosscheck as L
    k = int(sys.argv[1]); S = int(sys.argv[2]); tmo = float(sys.argv[3]) if len(sys.argv) > 3 else 10
    rng = random.Random(4242 + k)
    trip = hsearch.triples_of(k)
    pool = mp.Pool(1)
    stats = {'agree': 0, 'sympy_false_feasible': 0, 'sympy_false_infeasible': 0, 'sympy_timeout': 0,
             'dd_vs_ownlp_disagree': 0, 'feasible_truth': 0}
    examples = {'false_feasible': [], 'false_infeasible': [], 'timeout': []}
    t0 = time.time()
    for s in range(S):
        m = rng.randint(1, k - 1)
        T = rng.sample(trip, m)
        a = L.dd_feasible(T, k)
        b = L.own_lp(T, k)
        if a != b:
            stats['dd_vs_ownlp_disagree'] += 1
        stats['feasible_truth'] += a
        r = pool.apply_async(sympy_decide, (T, k))
        try:
            res = r.get(timeout=tmo)
        except mp.TimeoutError:
            stats['sympy_timeout'] += 1
            if len(examples['timeout']) < 5:
                examples['timeout'].append(T)
            pool.terminate()
            pool = mp.Pool(1)
            continue
        c = res[0] == 'feasible'
        if c == a:
            stats['agree'] += 1
        elif c and not a:
            stats['sympy_false_feasible'] += 1
            if len(examples['false_feasible']) < 5:
                examples['false_feasible'].append({'T': T, 'sympy_point_gaps': res[1], 'point_valid': res[2]})
        else:
            stats['sympy_false_infeasible'] += 1
            if len(examples['false_infeasible']) < 5:
                examples['false_infeasible'].append(T)
    pool.terminate()
    print(json.dumps({'k': k, 'samples': S, 'timeout_s': tmo, **stats, 'examples': examples,
                      'seconds': round(time.time() - t0, 1)}))


if __name__ == '__main__':
    main()
