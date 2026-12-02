# Lemma P brute force with numpy: all d<d'<=DMAX, all M in [12d'+1, 26d'], all x mod lcm(d,d')
import sys, numpy as np
from math import gcd
DMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 40
best = 10**9; arg = None; cases = 0
for d in range(1, DMAX + 1):
    for d2 in range(d + 1, DMAX + 1):
        l = d * d2 // gcd(d, d2)
        xs = np.arange(l, dtype=np.int64)
        for M in range(12 * d2 + 1, 26 * d2 + 1):
            a = (xs + M) // d - xs // d
            b = (xs + M) // d2 - xs // d2
            ok = (a >= 13) & (b >= 13)
            if ok.any():
                u = (a + b - ((xs + M) // l - xs // l))[ok]
                cases += int(ok.sum())
                m = int(u.min())
                if m < best:
                    best = m; arg = (d, d2, M, int(xs[ok][u.argmin()]))
print("Lemma P: d<d'<=%d, M in [12d'+1, 26d']: min union = %d at (d,d',M,x)=%s ; cases=%d" % (DMAX, best, arg, cases))
