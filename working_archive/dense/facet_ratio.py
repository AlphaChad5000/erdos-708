"""facet_ratio.py -- which sets violate Hall's condition in the largest-prime-facet graph, and how big are they?
For theta >= 1 compute  max over sets X of [2, M] of  |X| - theta * |N(X)|  by a minimum cut, and the smallest
set attaining it.  theta = 1: the largest deficiency.  If for theta slightly above 1 the maximum is 0, no set has
|X| > theta |N(X)|.  The sizes of the optimal sets show whether small violating sets exist.
Usage: python facet_ratio.py M offset"""
import sys, collections, networkx as nx
M = int(sys.argv[1]); c = int(sys.argv[2])
lp = list(range(M + 1))
for q in range(2, M + 1):
    if lp[q] == q:
        for m in range(q, M + 1, q): lp[m] = q
facet = [0, 0] + [a // lp[a] for a in range(2, M + 1)]
mult = collections.defaultdict(list)
for v in set(facet[2:]):
    d = -(c // v) * v
    while d < M - c:
        if d >= -c: mult[v].append(d + c)
        d += v
K = 1000
def best(j):                                   # theta = 1 + j/K
    G = nx.DiGraph()
    for v in mult:                              # one node per facet value (all a with that facet are alike)
        cnt = sum(1 for a in range(2, M + 1) if facet[a] == v) if False else None
    cntv = collections.Counter(facet[2:])
    for v, k in cntv.items():
        G.add_edge("s", ("v", v), capacity=K * k)
        for h in mult[v]: G.add_edge(("v", v), ("h", h))
    for h in range(M): G.add_edge(("h", h), "t", capacity=K + j)
    cut, (S, T) = nx.minimum_cut(G, "s", "t")
    val = (K * (M - 1) - cut) / K
    X = sum(cntv[n[1]] for n in S if n != "s" and n[0] == "v")
    H = sum(1 for n in S if n != "s" and n[0] == "h")
    return val, X, H
for j in (0, 1, 2, 4, 8, 16, 32):
    val, X, H = best(j)
    print("M=%d offset %d  theta=%.3f : max(|X| - theta|N(X)|) = %.3f ; smallest optimal set has %d elements, %d hosts (%.2f of M)"
          % (M, c, 1 + j / K, val, X, H, X / M), flush=True)
    if val <= 1e-9: break
