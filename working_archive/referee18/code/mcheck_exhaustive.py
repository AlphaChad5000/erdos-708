"""(c) Exhaustive direct test of Statement (M) by exact bipartite flow, over every window start.

For fixed (p, L) the sources are u <= L with P+(u) >= p, of class m_p(u).  Window element b is usable
by class m iff m | b.  Let M = lcm of all classes that occur.  Whether m | (a+i) depends only on
(a+i) mod M, so the whole bipartite graph for the window [a, a+L-1] depends only on a mod M: the
starts a = 1..M cover every window of L consecutive positive integers.

Window elements are aggregated by their 'type' (the set of classes dividing them); feasibility of the
transportation problem (all sources matched) is decided exactly by flowlib.feasible.
"""
import sys, time, math
from collections import Counter
import numpy as np
from common import primes_below, smooth_part, lcm_list
from flowlib import feasible


MODE = "true"


def classes(p, L):
    """MODE 'true': sources u<=L with P+(u)>=p (Statement (M)).
    MODE 'neg' (negative control): every u in [2, L] is a source with class m_p(u); this is false in
    general (e.g. L=4, window 5..8) and must be reported as failing."""
    pr = primes_below(p)
    c = Counter()
    for u in range(1, L + 1):
        m = smooth_part(u, pr)
        if u // m > 1 or (MODE == "neg" and u >= 2):
            c[m] += 1
    return c


def check_L(p, L, Mcap, stats):
    cl = classes(p, L)
    if not cl:
        return "nosources", 1, 0, 0
    ms = sorted(cl)
    cs = [cl[m] for m in ms]
    M = lcm_list(ms)
    if M > Mcap:
        return "skip", M, 0, 0
    K = len(ms)
    r = np.arange(M, dtype=np.int64)
    maskres = np.zeros(M, dtype=np.int64)
    for k, m in enumerate(ms):
        maskres |= ((r % m) == 0).astype(np.int64) << k
    umask, idres = np.unique(maskres, return_inverse=True)
    U = len(umask)
    # counts[a, t] = # of b in [a, a+L-1] with type t, for a = 1..M ; via prefix sums over residues
    span = M + L + 1
    ids_line = idres[np.arange(span) % M]
    counts = np.empty((M, U), dtype=np.int32)
    a = np.arange(1, M + 1)
    for t in range(U):
        pref = np.concatenate([[0], np.cumsum(ids_line == t)])
        counts[:, t] = pref[a + L] - pref[a]
    rows, first_idx = np.unique(counts, axis=0, return_index=True)
    # adjacency: class k can use type t iff bit k set in umask[t]
    adj = [[t for t in range(U) if (int(umask[t]) >> k) & 1] for k in range(K)]
    # greedy preference: most restrictive classes (largest m) first, fewest-bit types first
    pc = [bin(int(x)).count("1") for x in umask]
    type_pref = [sorted(adj[k], key=lambda t: pc[t]) for k in range(K)]
    order = list(range(K - 1, -1, -1))
    nfail = 0
    ngreedyfail = 0
    fails = []
    for i, row in enumerate(rows):
        ok, gok, deficit = feasible(cs, row.tolist(), adj, order=order, type_pref=type_pref, want_deficit=True)
        if not gok:
            ngreedyfail += 1
        if not ok:
            nfail += 1
            fails.append((int(first_idx[i]) + 1, deficit))
    stats.append((p, L, M, K, U, len(rows), ngreedyfail, nfail, fails[:3]))
    return ("FAIL" if nfail else "ok"), M, len(rows), nfail


def main():
    p = int(sys.argv[1])
    Lmax = int(sys.argv[2])
    Mcap = int(sys.argv[3])
    Lmin = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    global MODE
    MODE = sys.argv[5] if len(sys.argv) > 5 else "true"
    tag = "" if MODE == "true" else "_NEGCONTROL"
    out = open(f"../logs/mcheck_exhaustive_p{p}_L{Lmin}-{Lmax}{tag}.log", "w")
    stats = []
    t0 = time.time()
    total_rows = 0
    total_windows = 0
    anyfail = False
    for L in range(Lmin, Lmax + 1):
        t1 = time.time()
        res, M, nrows, nfail = check_L(p, L, Mcap, stats)
        total_rows += nrows
        if res in ("ok", "FAIL"):
            total_windows += M
        if res == "FAIL":
            anyfail = True
        line = f"p={p} L={L} M={M} result={res} distinct_count_vectors={nrows} [{time.time()-t1:.2f}s]"
        if stats and stats[-1][1] == L:
            st = stats[-1]
            line += f" classes={st[3]} types={st[4]} greedy_fail={st[6]} exact_fail={st[7]} {st[8]}"
        print(line, flush=True)
        out.write(line + "\n")
        out.flush()
    summ = (f"SUMMARY mode={MODE} p={p} L={Lmin}..{Lmax}: window starts checked (sum of M over L) = {total_windows}, "
            f"distinct instances solved = {total_rows}, any failure = {anyfail}, time {time.time()-t0:.1f}s")
    print(summ)
    out.write(summ + "\n")
    out.close()


if __name__ == "__main__":
    main()
