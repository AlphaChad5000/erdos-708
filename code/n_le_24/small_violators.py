"""Exhaustive search for small Hall violators of the one-missing-prime graph.

Fact used: if X is a set of j numbers with |N(X)| < j then every k in X is composite and
every prime p | k satisfies p <= |N(X)| <= j-1, because the multiples of k/p in the window
(at least p of them) all lie in N(X).  So violators of size <= s+2 consist of s-smooth numbers
where s is the largest prime <= j-1, and their neighbourhoods depend only on x modulo
L = prod_{p <= s} p^e (p^e <= M/2 < p^(e+1)).

For each M in the range and EVERY x mod L we take all s-smooth composites k <= M whose
neighbourhood has at most J-1 elements and test Hall's condition among them by bipartite
matching.  Any deficiency is reported.  No deficiency means: for these M there is no Hall
violator of size <= J in any window.
"""
import sys, math, time
from multiprocessing import Pool


def factor(n):
    out = []; d = 2; m = n
    while d * d <= m:
        if m % d == 0:
            e = 0
            while m % d == 0:
                m //= d; e += 1
            out.append((d, e))
        d += 1
    if m > 1: out.append((m, 1))
    return out


def work(args):
    M, s, J, lo, hi = args
    ps = [p for p in range(2, s + 1) if all(p % q for q in range(2, p))]
    cands = []
    for k in range(4, M + 1):
        f = factor(k)
        if f[-1][0] > s: continue
        if len(f) == 1 and f[0][1] == 1: continue
        cands.append((k, sorted(set(k // p for p, e in f))))
    mask = {}
    for k, fac in cands:
        for d in fac:
            if d not in mask:
                mask[d] = []
                for r in range(d):
                    m = 0
                    for i in range(1, M + 1):
                        if (r + i) % d == 0: m |= 1 << (i - 1)
                    mask[d].append(m)
    bad = 0; first = None; worst = 0
    for x in range(lo, hi):
        adj = []
        for k, fac in cands:
            m = 0
            for d in fac: m |= mask[d][x % d]
            if bin(m).count("1") <= J - 1:
                adj.append(m)
        n = len(adj)
        if n == 0: continue
        if n > worst: worst = n
        owner = {}
        def tryk(j, seen):
            m = adj[j] & ~seen[0]
            while m:
                low = m & -m
                seen[0] |= low
                o = owner.get(low)
                if o is None or tryk(o, seen):
                    owner[low] = j; return True
                m = adj[j] & ~seen[0]
            return False
        for j in range(n):
            if not tryk(j, [0]):
                bad += 1
                if first is None: first = x
                break
    return bad, first, worst


if __name__ == "__main__":
    s, J, M0, M1, W = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    ps = [p for p in range(2, s + 1) if all(p % q for q in range(2, p))]
    tot = 0; totbad = 0; t0 = time.time(); worst = 0
    with Pool(W) as pool:
        for M in range(M0, M1 + 1):
            L = 1
            for p in ps:
                q = 1
                while q * p <= M // 2: q *= p
                L *= q
            step = max(1, (L + W * 4 - 1) // (W * 4))
            jobs = [(M, s, J, a, min(L, a + step)) for a in range(0, L, step)]
            res = pool.map(work, jobs)
            b = sum(r[0] for r in res)
            worst = max(worst, max(r[2] for r in res))
            tot += L; totbad += b
            if b:
                print(f"  VIOLATOR at M={M}: {b} windows, e.g. x={[r[1] for r in res if r[1] is not None][0]}")
                sys.stdout.flush()
    print(f"s={s} (primes {ps}), degree cap {J-1}: M from {M0} to {M1}: {tot} windows checked, windows with a violator: {totbad}; most low-degree candidates in one window: {worst}   ({time.time()-t0:.0f}s)")
