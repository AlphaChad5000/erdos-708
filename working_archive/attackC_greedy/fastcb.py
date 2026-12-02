"""Fast evaluation and hill-climbing of the crude bound (CB) at large L:
   CB(m) = sum_{M > m, m not| M} def_M^+  /  (Psi(L//m) + eps_m),
def_M = c_M - N_M, N_M = # window elements of capped type exactly M.
(CB) <= 1 for all m implies that every exact-first greedy succeeds.

  python fastcb.py SEED P L STARTS STEPS
"""
import random, sys, time
import numpy as np
import gm


class CB:
    def __init__(self, inst):
        self.inst = inst
        self.ckey = inst.CE.astype(np.int64) @ inst.radix
        self.ms = np.array(inst.ms, dtype=object)
        self.msi = np.array(inst.ms, dtype=np.int64)
        self.ell = inst.L // self.msi

    def eval(self, x, detail=False):
        inst = self.inst
        E = inst.capped_matrix(x)
        key = E.astype(np.int64) @ inst.radix
        uk, cnt = np.unique(key, return_counts=True)
        pos = np.searchsorted(uk, self.ckey)
        pos = np.minimum(pos, len(uk) - 1)
        N = np.where(uk[pos] == self.ckey, cnt[pos], 0)
        dfc = np.maximum(inst.cdem - N, 0)
        mult = np.array([(x + inst.L) // m - x // m for m in inst.ms], dtype=np.int64)
        eps = mult - self.ell
        allow = inst.Psi[self.ell] + eps
        # S1[ci] = sum_{cj < ci} dfc[cj] (classes larger than m)
        S1 = np.concatenate([[0], np.cumsum(dfc)[:-1]])
        # S2[ci] = sum over classes M > m with m | M of dfc[M]
        S2 = (inst.CD.astype(np.int64) @ dfc) - dfc   # all multiples (they are all > m)
        tot = S1 - S2
        r = tot / allow
        i = int(np.argmax(r))
        out = (float(r[i]), inst.ms[i], int(tot[i]), int(allow[i]))
        if detail:
            return out, dfc, allow, tot
        return out


def climb(cb, rng, steps, x0):
    inst = cb.inst
    res = [x0 % (r ** a) for r, a in zip(inst.primes, inst.a)]
    cur = best = cb.eval(gm.x_from_residues(inst, res))
    bestres = list(res)
    for s in range(steps):
        new = list(res)
        for _ in range(1 if rng.random() < 0.7 else 2):
            j = rng.randrange(inst.k)
            q = inst.primes[j] ** inst.a[j]
            if rng.random() < 0.5:
                new[j] = rng.randrange(q)
            else:
                new[j] = (new[j] + rng.choice([-1, 1]) * rng.randrange(1, max(2, min(q, 20)))) % q
        val = cb.eval(gm.x_from_residues(inst, new))
        if val[0] >= cur[0] or rng.random() < 0.02:
            res, cur = new, val
            if val[0] > best[0]:
                best, bestres = val, list(new)
    return best, gm.x_from_residues(inst, bestres)


if __name__ == "__main__":
    seed, P, L, starts, steps = map(int, sys.argv[1:6])
    rng = random.Random(seed)
    t0 = time.time()
    inst = gm.Inst(P, L)
    cb = CB(inst)
    ov = None
    for st in range(starts):
        x0 = [gm.random_x(rng), gm.hostile_x(inst, rng, mode=rng.randrange(3)),
              gm.centred_x(inst, rng, rng.choice([0, 2, 5]))][st % 3]
        b, x = climb(cb, rng, steps, x0)
        if ov is None or b[0] > ov[0][0]:
            ov = (b, x)
    print("p %d L %d classes %d: worst CB ratio %.3f at class %s (sum %d, allowance %d), x = %d, %.0fs"
          % (P, L, inst.C, ov[0][0], ov[0][1], ov[0][2], ov[0][3], ov[1], time.time() - t0), flush=True)
