"""Refined crude bound (RCB) for exact-first (EF) greedies.

Under EF every class M first takes its exact hosts (capped type M); its deficit
d_M = (c_M - N_M)^+ is served by spare hosts (type t != M, M | t; spare_t =
(N_t - c_t)^+ for a class type, N_t otherwise).  The multiples of m taken by
larger classes M with m not | M ("intruders") are spare hosts in the up-set of
m, at most d_M per intruder.  Hence for ANY EF rule
    X_m <= F_m := max flow {intruders M, cap d_M} -> {spare types t in up(m), cap spare_t},
               edge M -> t iff M | t,
and if F_m <= Psi(L//m) + eps_m for every m, every EF greedy succeeds.
rcb(win) returns the worst ratio F_m / (Psi + eps)."""
import numpy as np
import gm


def spare_and_deficit(win):
    inst = win.inst
    ckey = inst.CE.astype(np.int64) @ inst.radix
    cd = dict(zip(ckey.tolist(), inst.cdem.tolist()))
    ct = np.array([cd.get(int(k), 0) for k in win.key], dtype=np.int64)
    spare = np.maximum(win.S - ct, 0)
    N = win.exact_supply()
    dfc = np.maximum(inst.cdem - N, 0)
    return spare, dfc


def rcb(win, only=None):
    inst = win.inst
    spare, dfc = spare_and_deficit(win)
    mult = win.D @ win.S
    ms = inst.ms
    ell = inst.L // np.array(ms)
    allow = inst.Psi[ell] + (mult - ell)
    worst = (0.0, None, 0, 0)
    ckey = inst.CE.astype(np.int64) @ inst.radix
    defic = np.nonzero(dfc)[0]
    for ci in (range(inst.C) if only is None else [inst.index[only]]):
        m = ms[ci]
        intr = [cj for cj in defic if cj < ci and ms[cj] % m]
        if not intr:
            continue
        ub = int(dfc[intr].sum())
        if ub <= worst[0] * allow[ci] and only is None:
            continue
        types = np.nonzero(win.D[ci] & (spare > 0))[0]
        nI, nT = len(intr), len(types)
        G = gm.Dinic(nI + nT + 2)
        s, t = nI + nT, nI + nT + 1
        for a, cj in enumerate(intr):
            G.add(s, a, int(dfc[cj]))
            row = win.D[cj, types]
            for b in np.nonzero(row)[0]:
                if int(win.key[types[b]]) != int(ckey[cj]):
                    G.add(a, nI + int(b), 10 ** 9)
        for b, tj in enumerate(types):
            G.add(nI + b, t, int(spare[tj]))
        F = G.maxflow(s, t)
        r = F / allow[ci]
        if r > worst[0]:
            worst = (float(r), m, int(F), int(allow[ci]))
    return worst


if __name__ == "__main__":
    inst = gm.Inst(13, 50000)
    w = inst.window(44730007660769294)
    print("RCB on the CB-violating window:", rcb(w))
    from crude import crude
    print("CB:", crude(inst, w))
