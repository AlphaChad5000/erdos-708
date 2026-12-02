"""margin.py -- safety margin of the window-free certificate (decreasing order, p = 19).
Multiply every negative piece value by c >= 1 and find the largest c for which no up-set has negative total.
Usage: python margin.py L [L ...]"""
import sys, bisect, numpy as np, networkx as nx, time
import closure as C
C.LIM = 10**13
P = C.P
for i, r in enumerate(P):
    d, N, t = C.TAB[r]; C.TAB[r] = (d, N, C.tnums(P[:i+1], 10**13))
def build(L):
    sm = C.tnums(P, L); lpf = {}
    for n in sm:
        for r in P:
            if n > 1 and n % r == 0: lpf[n] = r; break
    w = {n: C.Fval(lpf[n], L // n) for n in sm if n > 1}; w[1] = len(sm)
    return sm, lpf, w
def mincl(sm, lpf, w, c):
    wc = {n: (v if v >= 0 else c * v) for n, v in w.items()}
    G = nx.DiGraph(); neg = 0.0
    L = sm[-1] if False else None
    S = set(sm)
    for n in sm:
        top = lpf.get(n, 10**9)
        k = wc[n] - sum(wc.get(n * r, 0) for r in P if r <= top)
        if k < 0: G.add_edge("s", n, capacity=-k); neg += -k
        elif k > 0: G.add_edge(n, "t", capacity=k)
        for r in P:
            if n * r in S: G.add_edge(n, n * r)
    if "s" not in G or "t" not in G: return 0.0
    cut, _ = nx.minimum_cut(G, "s", "t")
    return cut - neg
for a in sys.argv[1:]:
    L = int(float(a)); t0 = time.time()
    sm, lpf, w = build(L)
    nneg = sum(1 for v in w.values() if v < 0); tot = sum(v for v in w.values() if v < 0)
    lo, hi = 1.0, 64.0
    if mincl(sm, lpf, w, lo) < -1e-9: print("L=%d FAILS at c=1" % L); continue
    while mincl(sm, lpf, w, hi) >= -1e-9 and hi < 1e4: hi *= 4
    for _ in range(12):
        mid = (lo + hi) / 2
        if mincl(sm, lpf, w, mid) >= -1e-9: lo = mid
        else: hi = mid
    print("L=%d  smooth=%d  negative pieces=%d (sum %d)  margin c=%.2f   (%.0fs)" % (L, len(sm), nneg, tot, lo, time.time() - t0), flush=True)
