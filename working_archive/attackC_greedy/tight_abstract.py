"""Are the good exact-first rules optimal for the abstract transport problem
(classes, capped types, divisibility), or does their success use the arithmetic
of windows?  Start from a real window, delete hosts one at a time (random order)
as long as (M) still holds (max flow = demand), until no host can be deleted
(a tight instance that still satisfies Hall).  Then run the rules.
  python tight_abstract.py SEED N P L"""
import sys, random
import numpy as np
import gm


def tighten(win, rng):
    inst = win.inst
    dem = gm.total_demand(inst)
    S = win.S.copy()
    order = [t for t in range(win.T) for _ in range(int(S[t]))]
    rng.shuffle(order)
    for t in order:
        if S[t] == 0:
            continue
        S[t] -= 1
        win.S = S
        if gm.maxflow(win) < dem:
            S[t] += 1
    win.S = S
    return win


if __name__ == "__main__":
    seed, N, p, L = map(int, sys.argv[1:5])
    rng = random.Random(seed)
    inst = gm.Inst(p, L)
    rules = ["small", "fewfut", "futdem", "maxfut", "prot", "pressure", "minfut", "exdem", "exmany", "extarget", "exlarge", "maxdem", "manyfut", "large"]
    fails = {r: 0 for r in rules}
    for it in range(N):
        x = [gm.random_x(rng), gm.hostile_x(inst, rng, mode=it % 3)][it % 2]
        w = tighten(inst.window(x), rng)
        assert gm.maxflow(w) == gm.total_demand(inst)
        for r in rules:
            if gm.greedy(w, r)["unserved"]:
                fails[r] += 1
    print("p %d L %d: %d tight abstract instances (hosts deleted from real windows while Hall holds); rule failures %s"
          % (p, L, N, fails), flush=True)
