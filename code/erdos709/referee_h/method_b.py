"""
Method B (independent of hsearch.py; shares no code with it).

Level-wise ("apriori") enumeration of ALL realisable triple systems for k points:
a system of size m+1 is tested only if every one of its m-subsets is realisable
(valid because realisability is closed under subsets).  Each test is from scratch:

  * cone feasibility: exact Phase-I simplex (Fractions, Bland's rule) for
        exists gaps g_m >= 1 (m = 0..k-2) with every equation x_i + x_l - 2 x_j = 0,
    where x_m = g_0 + ... + g_{m-1}.  (g >= 1 <=> g > 0 by homogeneity.)
  * distinct differences: exact rational RREF of the equation rows (in x-coordinates);
    functionals (x_j - x_i) and (x_j' - x_i') coincide on V iff their difference lies in the
    row space.

Prints the number of realisable systems of each size.  Usage: python method_b.py K [WORKERS]
"""
import sys, time, json
from fractions import Fraction
from itertools import combinations


def triples_of(k):
    return [(i, j, l) for i in range(k) for j in range(i + 1, k) for l in range(j + 1, k)]


def rref(rows, ncol):
    """Return list of (pivot_col, row) in reduced row echelon form (Fractions)."""
    R = [[Fraction(v) for v in r] for r in rows]
    piv = []
    r0 = 0
    for c in range(ncol):
        p = None
        for r in range(r0, len(R)):
            if R[r][c] != 0:
                p = r
                break
        if p is None:
            continue
        R[r0], R[p] = R[p], R[r0]
        inv = 1 / R[r0][c]
        R[r0] = [v * inv for v in R[r0]]
        for r in range(len(R)):
            if r != r0 and R[r][c] != 0:
                f = R[r][c]
                R[r] = [a - f * b for a, b in zip(R[r], R[r0])]
        piv.append(c)
        r0 += 1
        if r0 == len(R):
            break
    return [(piv[i], R[i]) for i in range(len(piv))]


def in_rowspace(E, v):
    v = [Fraction(a) for a in v]
    for c, row in E:
        if v[c] != 0:
            f = v[c]
            v = [a - f * b for a, b in zip(v, row)]
    return all(a == 0 for a in v)


def phase1_feasible(A, b):
    """Is {s >= 0 : A s = b} nonempty?  Exact tableau simplex, Bland's rule."""
    m = len(A)
    if m == 0:
        return True
    n = len(A[0])
    T = []
    for i in range(m):
        sgn = -1 if b[i] < 0 else 1
        row = [Fraction(sgn * a) for a in A[i]] + [Fraction(1 if j == i else 0) for j in range(m)] + [Fraction(sgn * b[i])]
        T.append(row)
    basis = [n + i for i in range(m)]
    W = n + m
    obj = [-sum(T[i][j] for i in range(m)) for j in range(n)] + [Fraction(0)] * m + [-sum(T[i][W] for i in range(m))]
    it = 0
    while True:
        it += 1
        if it > 10000:
            raise RuntimeError('simplex cycling?')
        e = None
        for j in range(W):
            if obj[j] < 0:
                e = j
                break
        if e is None:
            break
        best = None
        for i in range(m):
            if T[i][e] > 0:
                ratio = T[i][W] / T[i][e]
                if best is None or ratio < best[0] or (ratio == best[0] and basis[i] < basis[best[1]]):
                    best = (ratio, i)
        if best is None:
            raise RuntimeError('phase I unbounded (impossible)')
        r = best[1]
        pv = T[r][e]
        T[r] = [v / pv for v in T[r]]
        for i in range(m):
            if i != r and T[i][e] != 0:
                f = T[i][e]
                T[i] = [a - f * c for a, c in zip(T[i], T[r])]
        if obj[e] != 0:
            f = obj[e]
            obj = [a - f * c for a, c in zip(obj, T[r])]
        basis[r] = e
    return obj[W] == 0


def realisable(sys_triples, k):
    rows = []
    for (i, j, l) in sys_triples:
        r = [0] * k
        r[i] += 1
        r[l] += 1
        r[j] -= 2
        rows.append(r)
    E = rref(rows, k)
    # distinct differences on V
    difs = []
    for (i, j, l) in sys_triples:
        d = [0] * k
        d[j] += 1
        d[i] -= 1
        difs.append(d)
    for a in range(len(difs)):
        for c in range(a + 1, len(difs)):
            if in_rowspace(E, [p - q for p, q in zip(difs[a], difs[c])]):
                return False
    # cone feasibility with gaps g_m = 1 + s_m, s >= 0
    n = k - 1
    A = []
    b = []
    for r in rows:
        # coefficient of gap g on the equation: sum_{m > g} r[m]
        coef = [sum(r[m] for m in range(g + 1, k)) for g in range(n)]
        A.append(coef)
        b.append(-sum(coef))
    return phase1_feasible(A, b)


def test_chunk(args):
    cands, k, trip = args
    return [c for c in cands if realisable([trip[t] for t in c], k)]


def main():
    k = int(sys.argv[1])
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    trip = triples_of(k)
    N = len(trip)
    t0 = time.time()
    level = [(t,) for t in range(N) if realisable([trip[t]], k)]
    counts = {1: len(level)}
    tested = {1: N}
    pool = None
    if workers > 1:
        import multiprocessing as mp
        pool = mp.Pool(workers)
    allsets = {1: level}
    m = 1
    while level:
        S = set(level)
        # join step: sets sharing the first m-1 elements
        groups = {}
        for s in level:
            groups.setdefault(s[:-1], []).append(s[-1])
        cands = []
        for pre, lasts in groups.items():
            lasts.sort()
            for a, c in combinations(lasts, 2):
                cand = pre + (a, c)
                ok = True
                for drop in range(m - 1):        # the two subsets dropping a or c are in S by construction
                    sub = cand[:drop] + cand[drop + 1:]
                    if sub not in S:
                        ok = False
                        break
                if ok:
                    cands.append(cand)
        tested[m + 1] = len(cands)
        if pool is not None and len(cands) > 2000:
            chunk = (len(cands) + 4 * workers - 1) // (4 * workers)
            parts = [(cands[i:i + chunk], k, trip) for i in range(0, len(cands), chunk)]
            res = pool.map(test_chunk, parts)
            nxt = [c for part in res for c in part]
        else:
            nxt = test_chunk((cands, k, trip))
        nxt.sort()
        m += 1
        if nxt:
            counts[m] = len(nxt)
        level = nxt
        allsets[m] = nxt
        print(json.dumps({'level': m, 'candidates_tested': len(cands), 'realisable': len(nxt),
                          'elapsed': round(time.time() - t0, 1)}), flush=True)
    if pool is not None:
        pool.close()
        pool.join()
    top = max(counts)
    print(json.dumps({'k': k, 'counts': counts, 'tested': tested, 'max': top,
                      'max_systems': [[trip[t] for t in s] for s in allsets[top]][:30],
                      'seconds': round(time.time() - t0, 1)}))


if __name__ == '__main__':
    main()
