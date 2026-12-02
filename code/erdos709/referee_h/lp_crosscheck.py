"""
Spot check: cone feasibility decided three ways on random triple systems
  (1) hsearch.dd_add / strict_ok (double description, integer rays)
  (2) method_b.phase1_feasible (own exact simplex, Fractions)
  (3) sympy.solvers.simplex.linprog (sympy's exact rational simplex)
Feasibility = exists gaps g >= 1 with every x_i + x_l - 2x_j = 0.
Usage: python lp_crosscheck.py K SAMPLES
"""
import sys, random, json, time
from sympy import Matrix, Rational
from sympy.solvers.simplex import linprog, InfeasibleLPError
import hsearch, method_b


def gap_rows(T, k):
    rows = []
    for (i, j, l) in T:
        r = [0] * k
        r[i] += 1; r[l] += 1; r[j] -= 2
        rows.append([sum(r[m] for m in range(g + 1, k)) for g in range(k - 1)])
    return rows


def dd_feasible(T, k):
    rays = hsearch.initial_rays(k)
    full = (1 << (k - 1)) - 1
    for t in T:
        rays, _ = hsearch.dd_add(rays, t)
        if not rays or not hsearch.strict_ok(rays, full):
            return False
    return True


def own_lp(T, k):
    A = gap_rows(T, k)
    b = [-sum(r) for r in A]
    return method_b.phase1_feasible(A, b)


def sympy_lp(T, k):
    A = gap_rows(T, k)
    n = k - 1
    try:
        # g = 1 + s, s >= 0 (sympy default); equalities as A s <= -A1 and -A s <= A1
        A1 = [sum(r) for r in A]
        Aub = Matrix([r for r in A] + [[-v for v in r] for r in A])
        bub = Matrix([-v for v in A1] + [v for v in A1])
        linprog(Matrix([[0] * n]), Aub, bub)
        return True
    except InfeasibleLPError:
        return False


def main():
    k = int(sys.argv[1]); S = int(sys.argv[2])
    rng = random.Random(2026)
    trip = hsearch.triples_of(k)
    agree = 0; dis = []; nfeas = 0
    t0 = time.time()
    for s in range(S):
        m = rng.randint(1, k - 1)
        T = rng.sample(trip, m)
        a, b, c = dd_feasible(T, k), own_lp(T, k), sympy_lp(T, k)
        if a == b == c:
            agree += 1
            nfeas += a
        else:
            dis.append((T, a, b, c))
    print(json.dumps({'k': k, 'samples': S, 'agree': agree, 'feasible_count': nfeas,
                      'disagreements': dis[:10], 'seconds': round(time.time() - t0, 1)}))


if __name__ == '__main__':
    main()
