"""(LIC-d): for every class d and capped type t, how many hosts of type t did the
intruders of d take, and are all intrusion types <= L?  If at most one per (d, t)
and all types <= L, then INV-G follows (charge each intrusion to its type t, which is a
p-smooth number in [M, L] divisible by d)."""
import numpy as np
import gm
from exc import type_values


def lic_stats(win, rule):
    inst = win.inst
    g = gm.greedy(win, rule, record=True)
    taken = g["taken"]
    vals = type_values(win)
    ms = inst.ms
    worst = 0
    big = 0
    where = None
    for di in range(inst.C):
        d = ms[di]
        Dd = win.D[di]
        intr = [cj for cj in range(di) if ms[cj] % d]
        if not intr:
            continue
        per_t = taken[intr][:, Dd].sum(axis=0)
        idx = np.nonzero(Dd)[0]
        for k, tj in enumerate(idx):
            if per_t[k] > worst:
                worst, where = int(per_t[k]), (d, vals[tj])
            if per_t[k] and vals[tj] > inst.L:
                big += int(per_t[k])
    return dict(max_per_d_and_type=worst, at=where, intrusions_on_types_gt_L=big)


if __name__ == "__main__":
    W = [(31, 30000, 40322013063519293270256116), (29, 20000, 6456654883975678730147),
         (23, 20000, 99549881253390372469), (13, 50000, 44730007660769294), (17, 650, 2972658)]
    for p, L, x in W:
        inst = gm.Inst(p, L)
        w = inst.window(x)
        for r in ["small", "fewfut", "pressure", "maxfut"]:
            print(p, L, r, lic_stats(w, r), flush=True)
