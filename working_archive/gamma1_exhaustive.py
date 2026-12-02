"""Exhaustive check: for every M <= M0 and EVERY window (x mod lcm(1..M)), the graph
Gamma1([2, M], I) has a matching saturating [2, M].
k ~ position i  iff  (k/p) | (x + i) for some prime p | k   (primes k are adjacent to everything).
Adjacency depends only on x mod d for d <= M/2, so x mod lcm(1..M) covers all windows.
"""
import sys, math, time
from lib708 import factor

def run(M):
    L = 1
    for d in range(1, M + 1):
        L = L * d // math.gcd(L, d)
    comps = [k for k in range(2, M + 1) if not (len(factor(k)) == 1 and factor(k)[0][1] == 1)]
    facets = {k: sorted(set(k // p for p, e in factor(k))) for k in comps}
    full = (1 << M) - 1
    # mask[d][r] = bitmask of positions i in 1..M with (r + i) % d == 0
    mask = {}
    for d in range(1, M // 2 + 1):
        mask[d] = []
        for r in range(d):
            m = 0
            for i in range(1, M + 1):
                if (r + i) % d == 0:
                    m |= 1 << (i - 1)
            mask[d].append(m)
    nprimes = M - 1 - len(comps)
    order = sorted(comps, key=lambda k: -min(facets[k]))   # fewest hosts first
    bad = 0
    t0 = time.time()
    for x in range(L):
        adj = []
        for k in order:
            m = 0
            for d in facets[k]:
                m |= mask[d][x % d]
            adj.append(m)
        # bipartite matching with bitmasks (Kuhn)
        owner = {}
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
        ok = True
        for j in range(len(order)):
            if not tryk(j, [0]):
                ok = False
                break
        # primes need M - len(comps) >= nprimes free hosts: always true (M - len(comps) = nprimes + 1)
        if not ok:
            bad += 1
            if bad <= 3:
                print("   NO perfect matching: M =", M, "x =", x)
    print(f"M={M:2d}: windows checked {L:9d}, without a perfect matching: {bad}   ({time.time()-t0:.0f}s)")
    sys.stdout.flush()

for M in range(int(sys.argv[1]), int(sys.argv[2]) + 1):
    run(M)
