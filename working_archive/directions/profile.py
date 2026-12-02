"""loss/n and the largest deficiency share as functions of the angle, for named patterns (split 0.5).
usage: python profile.py p L delta pattern1,pattern2,...  [nang]"""
import sys, math, json
import numpy as np
from dirlib import Phi, Group, worst_loss
from search import patterns

p = int(sys.argv[1]); L = float(sys.argv[2]); delta = float(sys.argv[3])
if L < 2 ** 62:
    L = int(round(L))
names = sys.argv[4].split(",")
nang = int(sys.argv[5]) if len(sys.argv) > 5 else 31
nmin = (p * L / 8) ** (1 / 3)
phi = Phi(p, L)
P = patterns(p)
for name in names:
    c = P[name]
    g = Group(p, L, delta, c, phi=phi)
    g.set_split(0.5)
    qs = g.qs.tolist()
    cs = np.array([c.get(q, 0) for q in qs], dtype=float)
    lq = np.log(np.array(qs, dtype=float))
    # angles up to the largest admissible one, denser near 0
    thmax = math.pi / 2 if cs.min() >= 0 else math.atan(min(lq[cs < 0] / -cs[cs < 0]))
    for th in np.concatenate([[0, 0.003, 0.01, 0.03], np.linspace(0.05, thmax, nang)]):
        if th > thmax + 1e-12:
            continue
        A, B = math.cos(th), math.sin(th)
        if A < 1e-12:
            A = 0.0
        zt = A * lq + B * cs
        if zt.min() < -1e-9:
            continue
        tmax = A * g.logL + B * max(g.v.max(), 0) + 1e-9
        tg = np.linspace(0, tmax * 1.0001, 3000)
        S, H = g.curves(A, B, tg)
        with np.errstate(divide="ignore", invalid="ignore"):
            fr = np.where(S > 0, (S - H) / S, -np.inf)
        wl = worst_loss(S, H, tg, zt.max(), nmin=nmin)
        print(json.dumps(dict(pattern=name, th=round(float(th), 4), frac=round(float(fr.max()), 6),
                              loss_n=float("%.4g" % wl.get("loss_n", 0)), z_p=round(wl.get("z_p", 0), 4),
                              rho=round(wl.get("rho", 0), 5))), flush=True)
    del g
