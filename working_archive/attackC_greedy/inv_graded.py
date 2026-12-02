"""Time-graded charging invariant (INV-G) for a greedy rule:
   A(d, M) := multiples of d taken by intruders of d (classes M' > d, d not | M')
              among the classes M' >= M,
   G(d, M) := #{p-smooth s : M <= s <= L, d | s}   (smooth multiples of d in [M, L]).
INV-G: A(d, M) <= G(d, M) for all classes d and all M > d.  At the end (M just
above d) it gives X_d <= Psi(L//d) - 1, i.e. success.  An invariant of this
shape could be carried from class to class (each intruder M "uses up" the
smooth multiples of d that are >= M).  ratio() returns the worst A/G."""
import sys, random
import numpy as np
import gm


def worst_ratio(win, rule, rng=None):
    inst = win.inst
    g = gm.greedy(win, rule, rng=rng, record=True)
    taken = g["taken"]
    ms = inst.ms
    C = inst.C
    L = inst.L
    smooth = inst.smooth
    worst = (0.0, None, None, 0, 0)
    for di in range(C):
        d = ms[di]
        Dd = win.D[di]
        # smooth multiples of d up to L, as a sorted list
        sm = [s for s in range(d, L + 1, d) if smooth[s]]
        acc = 0
        for cj in range(di):           # classes larger than d, decreasing
            M = ms[cj]
            if M % d == 0:
                continue
            t = int(taken[cj, Dd].sum())
            if t == 0:
                continue
            acc += t
            Gv = sum(1 for s in sm if s >= M)
            r = acc / max(Gv, 1)
            if r > worst[0]:
                worst = (r, d, M, acc, Gv)
    return worst


if __name__ == "__main__":
    seed, N = int(sys.argv[1]), int(sys.argv[2])
    rules = sys.argv[3].split(",")
    rng = random.Random(seed)
    for (p, L) in [(13, 3000), (19, 3000), (23, 10000), (31, 10000)]:
        inst = gm.Inst(p, L)
        W = {r: (0,) for r in rules}
        for it in range(N):
            x = [gm.random_x(rng), gm.hostile_x(inst, rng, mode=it % 3), gm.centred_x(inst, rng, 2)][it % 3]
            w = inst.window(x)
            for r in rules:
                v = worst_ratio(w, r, rng)
                if v[0] > W[r][0]:
                    W[r] = v
        for r in rules:
            print(p, L, r, "worst A/G (ratio, d, M, A, G):", W[r], flush=True)
