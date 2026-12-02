"""Licence statement (EXc) in capped types.

def_m = (c_m - N_m)^+ with N_m = hosts of capped type exactly m.  A *licence*
is a capped type t <= L (as an integer) present in the window with spare hosts
(N_t > c_t, where c_t = 0 if t is not a class).  (EXc): the deficit units can
be matched to distinct licences t with m | t.  If (EXc) holds, the exact-first
greedy whose deficit hosts carry distinct licences succeeds, because then
X_m <= #{licences in the up-set of m} <= Psi(L//m) - 1.

exc_flow(win) returns (total deficit, matched)."""
import numpy as np
import gm


def type_values(win):
    inst = win.inst
    vals = []
    for row in win.TE:
        v = 1
        for e, r in zip(row, inst.primes):
            v *= r ** int(e)
        vals.append(v)
    return vals


def exc_flow(win):
    inst = win.inst
    N = win.exact_supply()
    dfc = np.maximum(inst.cdem - N, 0)
    tot = int(dfc.sum())
    if tot == 0:
        return 0, 0
    vals = type_values(win)
    ckey = inst.CE.astype(np.int64) @ inst.radix
    cdem_by_key = dict(zip(ckey.tolist(), inst.cdem.tolist()))
    lic = []
    for tj in range(win.T):
        if vals[tj] <= inst.L and win.S[tj] > cdem_by_key.get(int(win.key[tj]), 0):
            lic.append(tj)
    C = inst.C
    nl = len(lic)
    G = gm.Dinic(C + nl + 2)
    s, t = C + nl, C + nl + 1
    for ci in range(C):
        if dfc[ci]:
            G.add(s, ci, int(dfc[ci]))
            for li, tj in enumerate(lic):
                if win.D[ci, tj] and int(win.key[tj]) != int(ckey[ci]):
                    G.add(ci, C + li, 1)
    for li in range(nl):
        G.add(C + li, t, 1)
    return tot, G.maxflow(s, t)


if __name__ == "__main__":
    import random, sys
    seed, N = int(sys.argv[1]), int(sys.argv[2])
    rng = random.Random(seed)
    for (p, L) in [(11, 300), (13, 1000), (19, 2000), (23, 3000), (29, 5000), (13, 50000)]:
        inst = gm.Inst(p, L)
        bad = 0
        worst = 0
        for it in range(N):
            x = [gm.random_x(rng), gm.hostile_x(inst, rng, mode=rng.randrange(3)), gm.centred_x(inst, rng, 2)][it % 3]
            w = inst.window(x)
            tot, f = exc_flow(w)
            if f < tot:
                bad += 1
                worst = max(worst, tot - f)
        print(p, L, "windows", N, "EXc fails in", bad, "max shortfall", worst, flush=True)


def exc_objective(win):
    """(shortfall + principal ratio): principal ratio = max_m sum_{k} def_{mk} / #licences
    in the up-set of m (the Hall condition of (EXc) for principal up-sets).  A value
    >= 1 with shortfall 0 is not a failure; shortfall >= 1 is."""
    inst = win.inst
    N = win.exact_supply()
    dfc = np.maximum(inst.cdem - N, 0)
    if dfc.sum() == 0:
        return (0.0, None, 0, 0, 0)
    vals = type_values(win)
    ckey = inst.CE.astype(np.int64) @ inst.radix
    cdem_by_key = dict(zip(ckey.tolist(), inst.cdem.tolist()))
    islic = np.array([vals[tj] <= inst.L and win.S[tj] > cdem_by_key.get(int(win.key[tj]), 0)
                      for tj in range(win.T)])
    nlic = win.D[:, islic].sum(axis=1)
    dup = inst.CD.astype(np.int64) @ dfc      # deficits in the up-set of m
    r = np.where(nlic > 0, dup / np.maximum(nlic, 1), np.where(dup > 0, 99.0, 0.0))
    i = int(np.argmax(r))
    tot, f = exc_flow(win)
    return (float(tot - f) + min(float(r[i]), 0.999), inst.ms[i], int(dup[i]), int(nlic[i]), tot - f)
