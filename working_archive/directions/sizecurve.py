"""Deficiency of the size up-sets {m > L/x0} (centred window) for x0 from p to p^4:
frac = (S - H)/S and D = S - H.  The certified counterexamples used x0 < p^2 only.
usage: python sizecurve.py p L delta1,delta2,..."""
import sys, math, json
import numpy as np
from dirlib import Phi, Group

p = int(sys.argv[1]); L = float(sys.argv[2])
if L < 2 ** 62:
    L = int(round(L))
deltas = [float(v) for v in sys.argv[3].split(",")]
phi = Phi(p, L)
x0s = np.geomspace(2 * p, float(p) ** 4, 49)
res = {}
for d in deltas:
    g = Group(p, L, d, {}, phi=phi)
    g.set_split(0.5)
    res[d] = []
    for x0 in x0s:
        S, H = g.size_upset(g.L / x0)
        res[d].append((S, H))
    del g
for k, x0 in enumerate(x0s):
    rec = dict(p=p, L="%g" % L, x0=float("%.4g" % x0), x0_over_p=round(x0 / p, 2), u=round(math.log(x0) / math.log(p), 3))
    for d in deltas:
        S, H = res[d][k]
        rec["frac_%g" % d] = float("%.5g" % ((S - H) / S))
        rec["D_%g" % d] = float("%.5g" % (S - H))
    print(json.dumps(rec), flush=True)
