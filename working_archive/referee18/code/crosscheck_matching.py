"""Cross-check the two aggregated solvers used for (c) against a plain, unaggregated maximum bipartite
matching (scipy maximum_bipartite_matching, Hopcroft-Karp) on the full graph
sources u  --  window elements b,  edge iff m_p(u) | b.
Done for Statement (M) itself and for the negative-control variant (smooth u >= 2 also sources)."""
import random, time
import numpy as np
from collections import Counter
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from common import primes_below, smooth_part, lcm_list
from flowlib import feasible
import mcheck_random as MR


def full_matching(p, L, a, neg):
    pr = primes_below(p)
    srcs = [u for u in range(1, L + 1) if (u // smooth_part(u, pr) > 1) or (neg and u >= 2)]
    if not srcs:
        return True
    rows, cols = [], []
    for i, u in enumerate(srcs):
        m = smooth_part(u, pr)
        first = -(-a // m) * m
        for b in range(first, a + L, m):
            rows.append(i); cols.append(b - a)
    G = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(len(srcs), L))
    match = maximum_bipartite_matching(G, perm_type="column")
    return int((match >= 0).sum()) == len(srcs)


def aggregated_flowlib(p, L, a, neg):
    pr = primes_below(p)
    cl = Counter()
    for u in range(1, L + 1):
        m = smooth_part(u, pr)
        if u // m > 1 or (neg and u >= 2):
            cl[m] += 1
    if not cl:
        return True
    ms = sorted(cl)
    types = Counter()
    for b in range(a, a + L):
        types[tuple(k for k, m in enumerate(ms) if b % m == 0)] += 1
    tl = list(types)
    adj = [[t for t, ty in enumerate(tl) if k in ty] for k in range(len(ms))]
    return feasible([cl[m] for m in ms], [types[ty] for ty in tl], adj, order=list(range(len(ms) - 1, -1, -1)))


rnd = random.Random(2024)
agree = 0
infeas = 0
infeas_true = 0
nneg = 0
t0 = time.time()
for trial in range(3000):
    p = rnd.choice([2, 3, 5, 7, 11, 13, 17])
    L = rnd.randint(1, 300)
    a = rnd.choice([rnd.randint(1, 1000), rnd.randint(1, 10 ** 9)])
    neg = rnd.random() < 0.5
    r1 = full_matching(p, L, a, neg)
    r2 = aggregated_flowlib(p, L, a, neg)
    r3 = MR.check_window(p, L, a, NEG=neg)[0]
    assert r1 == r2 == r3, (p, L, a, neg, r1, r2, r3)
    agree += 1
    infeas += (not r1)
    nneg += neg
    infeas_true += (not r1 and not neg)
    if not r1 and not neg:
        print("TRUE-MODE FAILURE", p, L, a)
msg = (f"crosscheck: {agree} random instances (half of them negative-control variant): full Hopcroft-Karp, "
       f"aggregated flowlib, aggregated scipy max-flow all agree; {nneg} were negative-control instances; "
       f"{infeas} infeasible in total, of which {infeas_true} for Statement (M) itself; time {time.time()-t0:.0f}s")
print(msg)
open("../logs/crosscheck_matching.log", "w").write(msg + "\n")
