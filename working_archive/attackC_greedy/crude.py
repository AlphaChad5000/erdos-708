"""Crude bound (CB) for exact-first rules:
   X_m <= sum_{M > m, m not| M} def_M^+,   def_M = c_M - N_M (N_M = hosts of type exactly M).
(CB) is the statement  sum_{M > m, m not| M} def_M^+ <= Psi(L//m) + eps_m  for every class m;
if it holds, every exact-first greedy succeeds.  crude() returns the worst ratio."""
import numpy as np
from math import lcm


def crude(inst, w, refined=False):
    N = w.exact_supply()
    dfc = np.maximum(inst.cdem - N, 0)
    mult = w.D @ w.S
    ms = np.array(inst.ms, dtype=np.int64)
    ell = inst.L // ms
    allow = inst.Psi[ell] + (mult - ell)
    worst = (0.0, None, 0, 0)
    nz = np.nonzero(dfc)[0]
    for ci in range(inst.C):
        m = int(ms[ci])
        js = nz[nz < ci]
        if len(js) == 0:
            continue
        Ms = ms[js]
        keep = (Ms % m) != 0
        if refined:
            cnt = np.array([inst.L // lcm(m, int(M)) + 1 for M in Ms[keep]], dtype=np.int64)
            tot = int(np.minimum(dfc[js][keep], cnt).sum())
        else:
            tot = int(dfc[js][keep].sum())
        r = tot / allow[ci]
        if r > worst[0]:
            worst = (float(r), m, tot, int(allow[ci]))
    return worst
