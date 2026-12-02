"""Extra: for p = 13, 17, 19 decide (R_S) (gap method, early exit) for every set S that can occur as a prefix
S_i of some order, and list which orders pi satisfy (R_S) for all their prefixes.  Also confirms the
p = 19 decreasing-order failure directly with an explicit window."""
import sys, time, itertools
import numpy as np
from common import primes_below, prod, free_indicator, not_p_smooth_indicator
from rs_check import gap_method

out = open("../logs/orders.log", "w")


def log(s):
    print(s, flush=True)
    out.write(s + "\n")
    out.flush()


for p in (13, 17, 19):
    pr = primes_below(p)
    k = len(pr)
    t0 = time.time()
    res = {}
    for r in range(0, k):
        for S in itertools.combinations(pr, r):
            ok, fail, _ = gap_method(frozenset(S), p)
            res[frozenset(S)] = (ok, fail)
    good = [S for S in res if res[S][0]]
    log(f"p={p}: {len(good)} of {len(res)} sets S (|S|<{k}) satisfy (R_S)  [{time.time()-t0:.0f}s]")
    for S in sorted(res, key=lambda s: (len(s), sorted(s))):
        if not res[S][0] and len(S) <= 3:
            pass
    fails = sorted(((sorted(S), res[S][1]) for S in res if not res[S][0]), key=lambda x: (len(x[0]), x[0]))
    log(f"  failing sets (S, (c, x_c, G_c)) [first 12 by size]: {fails[:12]}")
    working = []
    for order in itertools.permutations(pr):
        if all(res[frozenset(order[:i])][0] for i in range(k)):
            working.append(order)
    log(f"  orders satisfying all (R_{{S_i}}): {len(working)} of {len(list(itertools.permutations(pr)))}; e.g. {working[:6]}")

# explicit window for the p = 19 decreasing-order failure
p = 19
S = [3, 5, 7, 11, 13, 17]
P = prod(S)
ok, fail, _ = gap_method(frozenset(S), p)
c, x, G = fail
l = x
f = free_indicator(S, 2 * P + l)
pref = np.concatenate([[0], np.cumsum(f)])
a = np.arange(P)
cnt = pref[a + l] - pref[a]
amin = int(np.argmin(cnt))
fl = free_indicator(S, l + 1)
nps = not_p_smooth_indicator(p, l + 1)
N = int((fl & nps).sum())
log(f"p=19 decreasing order fails (R_S) for S={S}: c={c}, x_c={x}, G_c={G}. Direct: the window "
    f"[{amin}, {amin+l-1}] of l={l} integers contains {int(cnt[amin])} integers free of S, "
    f"but N(l)=#{{t<=l free of S, not 19-smooth}}={N}.")
# check by brute force with gcd
import math
brute = sum(1 for j in range(amin, amin + l) if math.gcd(j, P) == 1)
log(f"  brute-force recount with gcd: {brute}")
