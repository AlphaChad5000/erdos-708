"""For a window and a rule: the non-exact hosts each class takes, as cofactors
sigma = type / class (capped), and simple statistics used in NOTES.md:
largest sigma used, how many non-exact hosts have type value > L, and the
largest number of non-exact hosts of one type taken by different classes."""
import sys
import numpy as np
import gm
from exc import type_values


def stats(win, rule, rng=None, show=False):
    inst = win.inst
    g = gm.greedy(win, rule, rng=rng, record=True)
    taken = g['taken']
    vals = type_values(win)
    ckey = inst.CE.astype(np.int64) @ inst.radix
    big = 0
    tot = 0
    maxsig = 1
    per_type = np.zeros(win.T, dtype=np.int64)
    for ci in range(inst.C):
        m = inst.ms[ci]
        row = taken[ci]
        for tj in np.nonzero(row)[0]:
            if int(win.key[tj]) == int(ckey[ci]):
                continue
            n = int(row[tj])
            tot += n
            sig = vals[tj] // m
            maxsig = max(maxsig, sig)
            if vals[tj] > inst.L:
                big += n
            per_type[tj] += n
            if show:
                print("class %d takes %d hosts of type %d (sigma %d)" % (m, n, vals[tj], sig))
    return dict(nonexact=tot, type_gt_L=big, max_sigma=maxsig, unserved=g['unserved'],
                max_per_type=int(per_type.max()), types_multi=int((per_type > 1).sum()))


if __name__ == "__main__":
    p, L, x = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    inst = gm.Inst(p, L)
    w = inst.window(x)
    for r in sys.argv[4].split(","):
        print(r, stats(w, r, show=len(sys.argv) > 5))
