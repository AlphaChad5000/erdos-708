"""Abstract instances (with 'counting': also every class m must have l_m or l_m + 1
hosts in its up-set, as in a real window): keep the classes, demands and type lattice of a real (p, L),
but let the supplies N_t be arbitrary (subject to Hall: max flow = total demand and
the same total L).  Hill-climb the supplies (move one unit between types) to make
a rule fail.  A failure here means the rule is not optimal for the abstract
divisibility transport problem, so a proof of its success on windows must use the
arithmetic of windows.   python abstract_climb.py SEED P L RULE STEPS"""
import sys, random
import numpy as np
import gm
from climb import rho


def counts_ok(inst, w):
    mult = w.D @ w.S
    ell = inst.L // np.array(inst.ms)
    return bool(np.all((mult >= ell) & (mult <= ell + 1)))


def run(seed, p, L, rule, steps, counting=False):
    rng = random.Random(seed)
    inst = gm.Inst(p, L)
    w = inst.window(gm.hostile_x(inst, rng))
    dem = gm.total_demand(inst)
    cur = rho(inst, w, rule, rng)
    best = cur
    for s in range(steps):
        S = w.S.copy()
        a = rng.choice([t for t in range(w.T) if S[t] > 0])
        b = rng.randrange(w.T)
        if a == b:
            continue
        S[a] -= 1
        S[b] += 1
        old = w.S
        w.S = S
        if (counting and not counts_ok(inst, w)) or gm.maxflow(w) < dem:
            w.S = old
            continue
        val = rho(inst, w, rule, rng)
        if val[0] >= cur[0] or rng.random() < 0.02:
            cur = val
            if val[0] > best[0]:
                best = val
        else:
            w.S = old
        if best[4] > 0:
            break
    return best


if __name__ == "__main__":
    seed, p, L = map(int, sys.argv[1:4])
    rule, steps = sys.argv[4], int(sys.argv[5])
    counting = len(sys.argv) > 6 and sys.argv[6] == "counting"
    print(p, L, rule, "counting constraints" if counting else "", "abstract best (rho, class, X, allowance, unserved):",
          run(seed, p, L, rule, steps, counting), flush=True)
