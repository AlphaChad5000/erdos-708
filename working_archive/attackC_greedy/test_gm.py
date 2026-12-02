"""Sanity checks of gm.py against a direct matching on actual integers."""
import random, sys
import networkx as nx
import gm

def direct(p, L, x):
    small = [q for q in gm.primes_upto(p) if q < p]
    def mp(n):
        m = 1
        for q in small:
            while n % q == 0:
                n //= q; m *= q
        return m, n
    G = nx.Graph()
    srcs = []
    for u in range(2, L + 1):
        m, r = mp(u)
        if r > 1:
            srcs.append(('u', u))
            for b in range(x + 1, x + L + 1):
                if b % m == 0:
                    G.add_edge(('u', u), ('b', b))
    G.add_nodes_from(srcs)
    M = nx.bipartite.maximum_matching(G, top_nodes=srcs)
    return sum(1 for s in srcs if s in M), len(srcs)

rng = random.Random(1)
bad = 0
for it in range(300):
    L = rng.randrange(8, 70)
    p = rng.choice([q for q in gm.primes_upto(L) if q >= 3])
    inst = gm.Inst(p, L)
    x = rng.randrange(10**6) if it % 2 else gm.hostile_x(inst, rng)
    w = inst.window(x)
    mf = gm.maxflow(w)
    tot = gm.total_demand(inst)
    dm, ns = direct(p, L, x)
    if tot != ns or mf != dm:
        bad += 1
        print("MISMATCH", p, L, x, mf, dm, tot, ns)
    for rule in gm.RULES:
        g = gm.greedy(w, rule, rng=rng)
        assert g['unserved'] >= tot - mf
print("checked; mismatches:", bad)
