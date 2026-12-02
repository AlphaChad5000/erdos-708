"""omega3.py -- check of the special case 'every element has at most three prime factors (with multiplicity)':
the fractional cover number should never exceed 2n.  Worst sets are searched as in lpworst.py, but only among
numbers k <= M with Omega(k) <= KMAX.   Usage: python omega3.py M seed KMAX"""
import sys, random, numpy as np
sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2], "2", "none"] + sys.argv[3:]
import importlib.util
src = open("lpworst.py").read().split('print("M =", M')[0]
exec(src)
KMAX = int(sys.argv[5])
pool = np.array([k for k in range(2, M + 1) if OMEGA[k] <= KMAX])
def worst_pool(V, n):
    best = 0
    starts = [list(pool[-n:]), list(rnd.sample(list(pool), n)), [k for k in pool if OMEGA[k] == KMAX][-n:]]
    r = M ** 0.5
    pairs = sorted({p * q for p in pr for q in pr if r / 3 < p <= q <= 3 * r and p * q <= M})
    if len(pairs) >= n: starts.append(pairs[-n:])
    for S in starts:
        if len(S) < n: continue
        val = -1
        for it in range(12):
            v, z = solve(V, S)
            if v <= val + 1e-7: break
            val = v
            w = z @ V0[:, pool]
            S = list(pool[np.argsort(-w, kind="stable")[:n]])
        best = max(best, val)
    return best
print("M =", M, " numbers with Omega <=", KMAX, ":", len(pool))
for kind in ("centre", "rand", "hostile"):
    for rep in range(2):
        V = window(kind)
        row = ["n=%d: %.3f" % (n, worst_pool(V, n) / n) for n in (M // 400, M // 150, M // 60, M // 20, M // 8)]
        print("%-8s worst tau*/n among such sets:  %s" % (kind, "   ".join(row)), flush=True)
