"""Robust version: for which window elements h does Gamma1([2,M], I minus {h}) still have a
matching saturating [2,M]?  (Equivalently: can h be the one unused element.)
We report, per window, the number of elements h that can NOT be left out ('essential' hosts)."""
import sys, random, math
from lib708 import *
from scipy.sparse.csgraph import maximum_bipartite_matching
from split_assign import tight_shift
from ds2 import centre_shift_exact

def essential(M, x):
    I0 = x + 1
    rows, cols = [], []
    n = M  # elements 1..M ; element 1 adjacent to all, primes adjacent to all
    for k in range(1, M + 1):
        f = factor(k) if k > 1 else ()
        if k == 1 or (len(f) == 1 and f[0][1] == 1):
            for i in range(M):
                rows.append(k - 1); cols.append(i)
            continue
        seen = set()
        for p, e in f:
            d = k // p
            first = ((I0 + d - 1) // d) * d
            for b in range(first, x + M + 1, d):
                if b not in seen:
                    seen.add(b); rows.append(k - 1); cols.append(b - I0)
    G = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(n, M))
    match = maximum_bipartite_matching(G, perm_type="column")   # match[row] = col
    if (match < 0).any():
        return None
    # hosts that can be matched to element 1 in some perfect matching = hosts reachable from
    # host(match of 1) by alternating paths: h -> element matched to h ... standard: host h can be
    # the partner of element 1 iff there is an alternating path; compute via BFS on directed graph.
    adj_el = [[] for _ in range(n)]
    for r, c in zip(rows, cols):
        adj_el[r].append(c)
    owner = [-1] * M
    for r in range(n):
        owner[match[r]] = r
    # start: host currently matched to element 1 (row 0) is 'free-able'.  From a free-able host h,
    # any host h' such that owner(h') is adjacent to h becomes free-able (move owner(h') to h).
    hosts_of = [set(a) for a in adj_el]
    el_adj_host = [[] for _ in range(M)]
    for r in range(n):
        for c in adj_el[r]:
            el_adj_host[c].append(r)
    free = {int(match[0])}
    stack = [int(match[0])]
    while stack:
        h = stack.pop()
        for r in el_adj_host[h]:
            if r == 0: continue
            h2 = int(match[r])
            if h2 not in free:
                free.add(h2); stack.append(h2)
    return M - len(free)

rng = random.Random(77)
for M in [12, 30, 60, 120, 250, 500]:
    res = {}
    for kind, gen in [("random", lambda: random_shift(M, rng)), ("tight", lambda: tight_shift(M, rng)),
                      ("centre", lambda: centre_shift_exact(M, rng.randrange(1, M + 1)))]:
        vals = [essential(M, gen()) for _ in range(40 if M <= 120 else 10)]
        res[kind] = (max(v for v in vals if v is not None), sum(1 for v in vals if v is None))
    print(f"M={M:4d}  max number of hosts that cannot be left unused:  " + "  ".join(f"{k}: {v[0]}" for k, v in res.items()))
    sys.stdout.flush()
