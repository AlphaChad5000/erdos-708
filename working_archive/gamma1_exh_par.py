"""Parallel exhaustive check of the matching statement for all windows of length M.
For each M and every x in [0, lcm(1..M)): Gamma1([2,M], (x, x+M]) has a matching
saturating all composites (primes are adjacent to every window element and there
are exactly pi(M)+1 window elements left over, so they always fit)."""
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

def setup(M):
    comps = [k for k in range(2, M + 1) if not (len(factor(k)) == 1 and factor(k)[0][1] == 1)]
    facets = {k: sorted(set(k // p for p, e in factor(k))) for k in comps}
    mask = {}
    for d in range(1, M // 2 + 1):
        mask[d] = []
        for r in range(d):
            m = 0
            for i in range(1, M + 1):
                if (r + i) % d == 0:
                    m |= 1 << (i - 1)
            mask[d].append(m)
    order = sorted(comps, key=lambda k: -min(facets[k]))
    return order, facets, mask

def work(args):
    M, lo, hi = args
    order, facets, mask = setup(M)
    fl = [[(d, mask[d]) for d in facets[k]] for k in order]
    n = len(order)
    bad = 0; first = None
    for x in range(lo, hi):
        adj = []
        for lst in fl:
            m = 0
            for d, md in lst:
                m |= md[x % d]
            adj.append(m)
        owner = {}
        ok = True
        for j in range(n):
            # iterative-safe recursive Kuhn
            def tryk(j, seen):
                m = adj[j] & ~seen[0]
                while m:
                    low = m & -m
                    seen[0] |= low
                    o = owner.get(low)
                    if o is None or tryk(o, seen):
                        owner[low] = j
                        return True
                    m = adj[j] & ~seen[0]
                return False
            if not tryk(j, [0]):
                ok = False; break
        if not ok:
            bad += 1
            if first is None: first = x
    return bad, first

if __name__ == "__main__":
    M0, M1, W = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    for M in range(M0, M1 + 1):
        L = 1
        for d in range(1, M + 1):
            L = L * d // math.gcd(L, d)
        t0 = time.time()
        chunks = W * 8
        step = (L + chunks - 1) // chunks
        jobs = [(M, a, min(L, a + step)) for a in range(0, L, step)]
        with Pool(W) as pool:
            res = pool.map(work, jobs)
        bad = sum(r[0] for r in res)
        firsts = [r[1] for r in res if r[1] is not None]
        print(f"M={M:2d}: windows checked {L:10d}, without a perfect matching: {bad}" + (f"  e.g. x={firsts[0]}" if firsts else "") + f"   ({time.time()-t0:.0f}s)")
        sys.stdout.flush()
