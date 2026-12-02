"""Intrusion analysis for one window: for class m, which larger classes M (m not | M)
took multiples of m, and how many.  Margin identity:
   free(m) - c_m = Psi(L//m) + eps_m - X_m,
eps_m = (#multiples of m in J) - L//m, X_m = multiples of m taken by non-multiple classes."""
import sys
import numpy as np
import gm

def intrusion(w, rule, m, rng=None, show=8):
    inst = w.inst
    g = gm.greedy(w, rule, rng=rng, record=True)
    taken = g['taken']
    ci = inst.index[m]
    Dm = w.D[ci]
    X = 0
    rows = []
    for cj in range(ci):
        M = inst.ms[cj]
        t = int(taken[cj, Dm].sum())
        if M % m != 0 and t:
            X += t
            rows.append((t, M, int(inst.cdem[cj])))
    ell = inst.L // m
    mult = int(w.S[Dm].sum())
    eps = mult - ell
    psi = int(inst.Psi[ell])
    rows.sort(reverse=True)
    return dict(X=X, psi=psi, eps=eps, margin=g['margins'][ci], top=rows[:show])

if __name__ == "__main__":
    p, L, x, m = map(int, sys.argv[1:5])
    inst = gm.Inst(p, L)
    w = inst.window(x)
    print("maxflow", gm.maxflow(w), "demand", gm.total_demand(inst))
    for rule in sys.argv[5].split(","):
        r = intrusion(w, rule, m)
        print(rule, r)
