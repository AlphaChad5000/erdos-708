"""Where does the deficiency come from?  For the centred window, every p-smooth m <= L contributes
b(x) = (Phi(x) - 1) - Phi(a/m) - Phi(a'/m) (sources minus hosts with smooth part exactly m), x = L/m.
Print, per zone of x, the number of smooth m, the sources and the net b, and the ratio b/sources.
usage: python zones.py p L delta"""
import sys, math, json
import numpy as np
from dirlib import Phi, Group

p = int(sys.argv[1]); L = float(sys.argv[2]); delta = float(sys.argv[3])
if L < 2 ** 62:
    L = int(round(L))
phi = Phi(p, L)
g = Group(p, L, delta, {}, phi=phi)
a = math.floor((g.L - 1) / 2); a2 = g.L - 1 - a
cnt = g.hist[:, 0]
src = g.svec
hst = phi(g.x * (a / g.L)) + phi(g.x * (a2 / g.L))
b = src - hst
edges = [1, 2, p, 3 * p, 10 * p, 50 * p, p * p, 5 * p * p, p ** 3, p ** 4, p ** 6, float("inf")]
names = ["[1,2)", "[2,p)", "[p,3p)", "[3p,10p)", "[10p,50p)", "[50p,p^2)", "[p^2,5p^2)", "[5p^2,p^3)", "[p^3,p^4)", "[p^4,p^6)", "[p^6,L]"]
for lo, hi, nm in zip(edges[:-1], edges[1:], names):
    sel = (g.x >= lo) & (g.x < hi)
    n_m = float(cnt[sel].sum())
    S = float((cnt * src)[sel].sum())
    B = float((cnt * b)[sel].sum())
    pos = float((cnt * np.maximum(b, 0))[sel].sum())
    print(json.dumps(dict(zone=nm, smooth_m=n_m, sources=S, net_b=B, positive_b=pos,
                          ratio=(B / S if S > 0 else None))), flush=True)
