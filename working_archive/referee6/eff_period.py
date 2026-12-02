# effective period: lcm of the facets of those k in [2,M] that have |N(k)| <= 23 for at least one window position
# (decided exactly for each k by enumerating x modulo lcm(facets of k), which divides k).
import sys
from math import gcd
import r6lib
def lcm(a, b): return a * b // gcd(a, b)
def survivors(M, cap=23):
    out = []
    for k in range(2, M + 1):
        fs = r6lib.pf(k)
        facets = sorted(set(k // p for p in fs))
        if fs[-1] > cap or any(M // d > cap for d in facets):
            continue
        l = 1
        for d in facets: l = lcm(l, d)
        best = 10**9
        for x in range(l):
            m = 0
            for d in facets:
                m |= r6lib.prog_mask(d, x, M)
            c = m.bit_count()
            if c < best:
                best = c
                if best <= cap: break
        if best <= cap:
            out.append((k, facets))
    return out
if __name__ == "__main__":
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    for M in range(lo, hi + 1):
        sv = survivors(M)
        P = 1
        for k, f in sv:
            for d in f: P = lcm(P, d)
        print(M, "survivors", len(sv), "effective period", P, "%.2e" % P)
