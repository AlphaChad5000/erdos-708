"""
Certified version of Method B.  Same level-wise enumeration, but every decision carries a
certificate that is re-checked with pure integer arithmetic, independently of how it was found:

  ACCEPT  (system T realisable): an integer point x_0 < ... < x_{k-1} satisfying every equation
          of T, at which the |T| differences are pairwise distinct.  (Found as a positive
          combination of an LP point and random interior points; verified directly.)
  REJECT, type 'dup': integers lam_r and a pair (a, c) with
          sum_r lam_r (x_i + x_l - 2 x_j)_r  ==  s * ((x_j - x_i)_a - (x_j - x_i)_c)   (s != 0)
          as linear forms; then the two differences coincide on every solution.
  REJECT, type 'cone': integers y_r with  phi = sum_r y_r (x_i + x_l - 2x_j)_r  having, in gap
          coordinates phi = sum_g c_g (x_{g+1} - x_g), all c_g >= 0 and some c_g > 0.  Any strictly
          increasing solution would give 0 = phi(x) > 0  (Stiemke alternative).
  Candidates never tested are rejected by subset closure (some subset already rejected).

Usage: python cert_b.py K [WORKERS]
"""
import sys, time, json, random
from fractions import Fraction
from itertools import combinations
from math import gcd, lcm


def triples_of(k):
    return [(i, j, l) for i in range(k) for j in range(i + 1, k) for l in range(j + 1, k)]


def eq_row(t, k):
    i, j, l = t
    r = [0] * k
    r[i] += 1
    r[l] += 1
    r[j] -= 2
    return r


def dif_row(t, k):
    i, j, l = t
    d = [0] * k
    d[j] += 1
    d[i] -= 1
    return d


def to_gap(form, k):
    # linear form sum_m f_m x_m with sum_m f_m == 0  ->  coefficients on gaps g_m = x_{m+1}-x_m
    # x_m = x_0 + sum_{g<m} gap_g, and the x_0 coefficient is sum f = 0
    return [sum(form[m] for m in range(g + 1, k)) for g in range(k - 1)]


def rref_track(rows, ncol):
    """RREF with transformation: returns list of (pivot, row, comb) with row = sum comb[r]*rows[r]."""
    nr = len(rows)
    R = [[Fraction(v) for v in r] for r in rows]
    P = [[Fraction(1 if a == b else 0) for b in range(nr)] for a in range(nr)]
    piv = []
    r0 = 0
    for c in range(ncol):
        p = None
        for r in range(r0, nr):
            if R[r][c] != 0:
                p = r
                break
        if p is None:
            continue
        R[r0], R[p] = R[p], R[r0]
        P[r0], P[p] = P[p], P[r0]
        inv = 1 / R[r0][c]
        R[r0] = [v * inv for v in R[r0]]
        P[r0] = [v * inv for v in P[r0]]
        for r in range(nr):
            if r != r0 and R[r][c] != 0:
                f = R[r][c]
                R[r] = [a - f * b for a, b in zip(R[r], R[r0])]
                P[r] = [a - f * b for a, b in zip(P[r], P[r0])]
        piv.append(c)
        r0 += 1
        if r0 == nr:
            break
    return [(piv[i], R[i], P[i]) for i in range(len(piv))]


def span_comb(E, v, nr):
    """If v in row space, return lam (Fractions, len nr) with sum lam_r rows_r = v, else None."""
    v = [Fraction(a) for a in v]
    lam = [Fraction(0)] * nr
    for c, row, comb in E:
        if v[c] != 0:
            f = v[c]
            v = [a - f * b for a, b in zip(v, row)]
            lam = [a + f * b for a, b in zip(lam, comb)]
    if all(a == 0 for a in v):
        return lam
    return None


def phase1(A, b):
    """{s >= 0 : A s = b}.  Returns ('feas', s) or ('infeas', y) with y^T A <= 0, y^T b > 0."""
    m = len(A)
    n = len(A[0])
    sg = [(-1 if b[i] < 0 else 1) for i in range(m)]
    T = []
    for i in range(m):
        T.append([Fraction(sg[i] * a) for a in A[i]] + [Fraction(1 if j == i else 0) for j in range(m)] + [Fraction(sg[i] * b[i])])
    basis = [n + i for i in range(m)]
    W = n + m
    obj = [-sum(T[i][j] for i in range(m)) for j in range(n)] + [Fraction(0)] * m + [-sum(T[i][W] for i in range(m))]
    while True:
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
        r = best[1]
        pv = T[r][e]
        T[r] = [v / pv for v in T[r]]
        for i in range(m):
            if i != r and T[i][e] != 0:
                f = T[i][e]
                T[i] = [a - f * c for a, c in zip(T[i], T[r])]
        f = obj[e]
        obj = [a - f * c for a, c in zip(obj, T[r])]
        basis[r] = e
    if obj[W] == 0:
        s = [Fraction(0)] * n
        for i in range(m):
            if basis[i] < n:
                s[basis[i]] = T[i][W]
        return ('feas', s)
    # duals of the sign-adjusted system: pi_i = 1 - reduced cost of artificial i
    pi = [1 - obj[n + i] for i in range(m)]
    y = [pi[i] * sg[i] for i in range(m)]
    return ('infeas', y)


def to_int(vec):
    L = 1
    for v in vec:
        L = lcm(L, Fraction(v).denominator)
    w = [int(Fraction(v) * L) for v in vec]
    g = 0
    for v in w:
        g = gcd(g, v)
    if g == 0:
        return w
    return [v // g for v in w]


def decide(sys_triples, k, rng):
    rows = [eq_row(t, k) for t in sys_triples]
    nr = len(rows)
    E = rref_track(rows, k)
    difs = [dif_row(t, k) for t in sys_triples]
    for a in range(nr):
        for c in range(a + 1, nr):
            v = [p - q for p, q in zip(difs[a], difs[c])]
            lam = span_comb(E, v, nr)
            if lam is not None:
                # scale: sum lam_r rows_r = v ; integerise lam and v together
                L = 1
                for x in lam:
                    L = lcm(L, x.denominator)
                return ('dup', (a, c, [int(x * L) for x in lam], L))
    n = k - 1
    A = [to_gap(r, k) for r in rows]
    b = [-sum(row) for row in A]
    status, z = phase1(A, b)
    if status == 'infeas':
        return ('cone', to_int(z))
    # accepted: build an integer point with distinct differences.
    g0 = [1 + s for s in z]                    # strictly positive gaps, solution of all equations
    # null space basis of A (gap coordinates) to perturb within V
    G = rref_track(A, n) if A else []
    pivs = [c for c, _, _ in G]
    free = [c for c in range(n) if c not in pivs]
    basis = []
    for f in free:
        v = [Fraction(0)] * n
        v[f] = Fraction(1)
        for c, row, _ in G:
            v[c] = -row[f]
        basis.append(v)
    for attempt in range(500):
        scale = Fraction(1, 10 ** (1 + attempt // 50))
        gaps = list(g0)
        for v in basis:
            cf = Fraction(rng.randint(-1000, 1000), 1000) * scale
            gaps = [a + cf * b2 for a, b2 in zip(gaps, v)]
        if any(gp <= 0 for gp in gaps):
            continue
        gi = to_int(gaps)
        x = [0]
        for gp in gi:
            x.append(x[-1] + gp)
        if verify_accept(sys_triples, x):
            return ('ok', x)
    raise RuntimeError('accepted system without a verified point: %r' % (sys_triples,))


# ---------------- verifiers (integer arithmetic only) ----------------

def verify_accept(T, x):
    if any(x[m + 1] <= x[m] for m in range(len(x) - 1)):
        return False
    if any(x[i] + x[l] != 2 * x[j] for (i, j, l) in T):
        return False
    ds = [x[j] - x[i] for (i, j, l) in T]
    return len(set(ds)) == len(ds)


def verify_dup(T, k, cert):
    a, c, lam, L = cert
    if L == 0:
        return False
    tot = [0] * k
    for lr, t in zip(lam, T):
        r = eq_row(t, k)
        tot = [p + lr * q for p, q in zip(tot, r)]
    v = [p - q for p, q in zip(dif_row(T[a], k), dif_row(T[c], k))]
    return tot == [L * q for q in v]


def verify_cone(T, k, y):
    if len(y) != len(T):
        return False
    phi = [0] * k
    for yr, t in zip(y, T):
        r = eq_row(t, k)
        phi = [p + yr * q for p, q in zip(phi, r)]
    cg = to_gap(phi, k)
    if all(c >= 0 for c in cg) and any(c > 0 for c in cg):
        return True
    if all(c <= 0 for c in cg) and any(c < 0 for c in cg):
        return True
    return False


def work(args):
    cands, k, trip, seed = args
    rng = random.Random(seed)
    acc = []
    stats = {'ok': 0, 'dup': 0, 'cone': 0, 'bad': 0}
    for cnd in cands:
        T = [trip[t] for t in cnd]
        kind, cert = decide(T, k, rng)
        if kind == 'ok':
            good = verify_accept(T, cert)
            if good:
                acc.append((cnd, cert))
        elif kind == 'dup':
            good = verify_dup(T, k, cert)
        else:
            good = verify_cone(T, k, cert)
        if not good:
            stats['bad'] += 1
        else:
            stats[kind] += 1
    return acc, stats


def main():
    k = int(sys.argv[1])
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    trip = triples_of(k)
    N = len(trip)
    t0 = time.time()
    pool = None
    if workers > 1:
        import multiprocessing as mp
        pool = mp.Pool(workers)
    acc, st = work(([(t,) for t in range(N)], k, trip, 0))
    level = sorted(c for c, _ in acc)
    witness = {c: x for c, x in acc}
    report = {1: {'tested': N, **st}}
    print(json.dumps({'level': 1, **report[1]}), flush=True)
    m = 1
    tot = dict(st)
    while level:
        S = set(level)
        groups = {}
        for s in level:
            groups.setdefault(s[:-1], []).append(s[-1])
        cands = []
        for pre, lasts in groups.items():
            lasts.sort()
            for a, c in combinations(lasts, 2):
                cand = pre + (a, c)
                if all((cand[:d] + cand[d + 1:]) in S for d in range(m - 1)):
                    cands.append(cand)
        if pool is not None and len(cands) > 2000:
            chunk = (len(cands) + 8 * workers - 1) // (8 * workers)
            parts = [(cands[i:i + chunk], k, trip, 1000 * m + i) for i in range(0, len(cands), chunk)]
            res = pool.map(work, parts)
        else:
            res = [work((cands, k, trip, 1000 * m))]
        acc = [a for part in res for a in part[0]]
        st = {'ok': 0, 'dup': 0, 'cone': 0, 'bad': 0}
        for part in res:
            for key in st:
                st[key] += part[1][key]
        for key in tot:
            tot[key] += st[key]
        m += 1
        level = sorted(c for c, _ in acc)
        if acc:
            witness = {c: x for c, x in acc}
        report[m] = {'tested': len(cands), **st}
        print(json.dumps({'level': m, **report[m], 'elapsed': round(time.time() - t0, 1)}), flush=True)
    if pool is not None:
        pool.close()
        pool.join()
    top = max(mm for mm in report if report[mm]['ok'] > 0)
    print(json.dumps({'k': k, 'levels': report, 'totals': tot, 'max_realisable_size': top,
                      'example_max': [[trip[t] for t in c] + [witness[c]] for c in list(witness)[:5]],
                      'seconds': round(time.time() - t0, 1)}))


if __name__ == '__main__':
    main()
