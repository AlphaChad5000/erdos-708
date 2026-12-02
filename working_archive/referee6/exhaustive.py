# Referee 6: exhaustive search for a counterexample to Theorem S'' for small M.
# For every x modulo lcm(1..floor(M/2)) (the graph depends on x only through x mod d for facets d <= M/2):
#   K = all k in [2, M] with |N(k)| <= 23 (no other assumption);  test: is K matchable?  (vectorised greedy;
#   every window where greedy fails is re-examined exactly with r6lib.check_window).
# usage: python exhaustive.py Mlo Mhi [nproc] [limit_windows_per_M]
import sys, time
from math import gcd
import numpy as np
from multiprocessing import Pool
import r6lib

CAP = 23
CHUNK = 1 << 18

def lcm_upto(n):
    l = 1
    for d in range(1, n + 1):
        l = l * d // gcd(l, d)
    return l

def setup(M):
    half = M // 2
    tabs = {}
    for d in range(1, half + 1):
        t = np.zeros(d, dtype=np.uint64)
        for r in range(d):
            m = 0
            for i in range(M):
                if (r + 1 + i) % d == 0:
                    m |= 1 << i
            t[r] = m
        tabs[d] = t
    ks = []
    for k in range(2, M + 1):
        fs = r6lib.pf(k)
        facets = sorted(set(k // p for p in fs))
        # static skip: a facet with at least 24 multiples in every window
        if any(M // d >= CAP + 1 for d in facets):
            continue
        ks.append((k, facets))
    # greedy order: ascending expected degree
    ks.sort(key=lambda kf: sum(M / d for d in kf[1]))
    return tabs, ks

def work(args):
    M, a, b = args
    tabs, ks = setup(M)
    half = M // 2
    xs = np.arange(a, b, dtype=np.int64)
    A = {}
    for d in range(1, half + 1):
        A[d] = tabs[d][xs % d]
    one = np.uint64(1)
    zero = np.uint64(0)
    nfail_total = 0
    fails = None
    # two greedy passes (lowest free bit / highest-degree-last is static); windows failing pass 1 go to exact
    used = np.zeros(len(xs), dtype=np.uint64)
    fail = np.zeros(len(xs), dtype=bool)
    ncand = np.zeros(len(xs), dtype=np.int32)
    for k, facets in ks:
        nb = A[facets[0]]
        for d in facets[1:]:
            nb = nb | A[d]
        incl = np.bitwise_count(nb) <= CAP
        ncand += incl
        avail = nb & ~used
        pick = avail & (~avail + one)
        pick = np.where(incl, pick, zero)
        fail |= incl & (avail == zero)
        used |= pick
    idx = np.nonzero(fail)[0]
    viol = []
    for j in idx:
        x = int(xs[j])
        v = r6lib.check_window(M, x, CAP)
        if v is not None:
            viol.append((x, v))
    return (len(xs), len(idx), viol, int(ncand.max()), int(ncand.min()))

def main():
    Mlo, Mhi = int(sys.argv[1]), int(sys.argv[2])
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 18
    limit = int(sys.argv[4]) if len(sys.argv) > 4 else None
    t00 = time.time()
    with Pool(nproc) as pool:
        for M in range(Mlo, Mhi + 1):
            t0 = time.time()
            period = lcm_upto(M // 2)
            top = period if limit is None else min(period, limit)
            tasks = [(M, a, min(a + CHUNK, top)) for a in range(0, top, CHUNK)]
            tot = nf = 0
            viols = []
            cmax, cmin = 0, 10 ** 9
            for (n, f, v, c1, c0) in pool.imap_unordered(work, tasks, chunksize=1):
                tot += n
                nf += f
                viols.extend(v)
                cmax = max(cmax, c1)
                cmin = min(cmin, c0)
            print("M=%d period=%d windows=%d%s greedy-fail(exact recheck)=%d  |K| in [%d,%d]  VIOLATORS=%d  %.1fs"
                  % (M, period, tot, "" if top == period else " (TRUNCATED)", nf, cmin, cmax, len(viols), time.time() - t0),
                  flush=True)
            for x, v in viols[:5]:
                print("   VIOLATOR x=%d X=%s" % (x, v), flush=True)
    print("total time %.1f" % (time.time() - t00))

if __name__ == "__main__":
    main()
