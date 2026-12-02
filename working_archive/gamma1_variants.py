"""Deficiency of restricted versions of the one-missing-prime matching graph on S = composites of [2, M].
 aligned : k ~ the aligned multiple x + k - (x mod (k/p)) of each facet k/p only
 top     : k ~ all window multiples of k/P+(k) only (largest prime removed)
 bottom  : k ~ all window multiples of k/pmin(k) only (smallest prime removed)
 full    : all facets (Gamma1)
"""
import sys, random, time
from lib708 import *
from scipy.sparse.csgraph import maximum_bipartite_matching
from split_assign import tight_shift
from ds2 import centre_shift_exact

def defic(M, x, mode):
    I0 = x + 1
    rows, cols = [], []
    n = 0
    for k in range(2, M + 1):
        f = factor(k)
        if len(f) == 1 and f[0][1] == 1:
            continue
        ps = [p for p, e in f]
        if mode == "top": ps = [ps[-1]]
        if mode == "bottom": ps = [ps[0]]
        seen = set()
        for p in ps:
            d = k // p
            if mode == "aligned":
                cand = [x + k - (x % d)]
            else:
                first = ((I0 + d - 1) // d) * d
                cand = range(first, x + M + 1, d)
            for b in cand:
                if b not in seen:
                    seen.add(b); rows.append(n); cols.append(b - I0)
        n += 1
    G = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(n, M))
    match = maximum_bipartite_matching(G, perm_type="column")
    return n - int((match >= 0).sum()), n

rng = random.Random(11)
for M in [int(v) for v in sys.argv[1].split(",")]:
    for name, x in [("tight", tight_shift(M, rng)), ("random", random_shift(M, rng)), ("centre-mid", centre_shift_exact(M, (M + 1) // 2)), ("centre-1/3", centre_shift_exact(M, M // 3))]:
        res = []
        for mode in ["aligned", "top", "bottom", "full"]:
            d, n = defic(M, x, mode)
            res.append(f"{mode}={d}")
        print(f"M={M:5d} {name:11s} composites={n:5d}  deficiency: " + "  ".join(res))
    sys.stdout.flush()
