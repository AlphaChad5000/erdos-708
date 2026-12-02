"""halfspace.py -- stress test of the Theorem-D-only certificate on the up-sets {m 19-smooth : m > X}
(weights proportional to log q on the primes below 19 and 1 on the primes from 19 on; p = 19, all sources).
CERT = sum over cores g (g > X >= g / P+(g)) of max(0, z0(l;Q) - |Q| - Lambda(l;Q)),  l = floor(L/g), Q = primes < P+(g).
Src  = #{u <= L : u not 19-smooth, 19-smooth part of u > X}."""
import sys, bisect
from weak import Sieve
sys.setrecursionlimit(100000)
P = [2, 3, 5, 7, 11, 13, 17]
sv = Sieve(P)
def smooth(lim):
    xs = [1]
    for r in P:
        new = []
        for x in xs:
            y = x
            while y <= lim: new.append(y); y *= r
        xs = new
    return sorted(xs)
def run(L):
    sm = smooth(L)
    # rough numbers > 1 up to L/1: Phi_19(y) - 1 by sieve
    rough = bytearray([1]) * (L + 1); rough[0] = 0
    for r in P: rough[::r] = bytearray(len(rough[::r]))
    cnt = [0] * (L + 1); s = 0
    for i in range(1, L + 1):
        s += rough[i]; cnt[i] = s                       # cnt[y] = Phi_19(y)  (1 is counted)
    worst = None
    for c in [19, 25, 40, 60, 100, 150, 200, 300, 400, 600, 800, 1200, 2000, 5000]:
        X = L // c
        if X < 1: continue
        src = sum(cnt[L // m] - 1 for m in sm if m > X)
        cert = 0
        for g in sm:
            if g <= X or g == 1: continue
            k = max(i for i, r in enumerate(P) if g % r == 0)     # P+(g) = P[k]
            if g // P[k] > X: continue
            cert += sv.lower(L // g, k)
        if worst is None or cert - src < worst[0]: worst = (cert - src, c, X, src, cert)
        print("   L=%d  L/X=%d  Src=%d  CERT=%d  margin %d" % (L, c, src, cert, cert - src), flush=True)
    return worst
for a in sys.argv[1:]:
    print("L=%d worst (margin, L/X, X, Src, CERT): %s" % (int(float(a)), run(int(float(a)))))
