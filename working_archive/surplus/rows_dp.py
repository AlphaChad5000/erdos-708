"""rows_dp.py -- p = 19, T0 = {2,3}.  For every integer lam >= 1 and every staircase W of numbers 2^a 3^b:
   value(W) = q(lam / corner) + sum over rows below the corner of r(lam / (2^alpha(b) 3^b))
(quadrant at the top-left corner, one row piece for each b below it).  Computes the minimum over all staircases.
Usage: python rows_dp.py LAM_LO LAM_HI"""
import sys, numpy as np
from tables import q, r
def vmin(lams):
    lams = np.asarray(lams, dtype=np.int64)
    lam_max = int(lams.max())
    amax = lam_max.bit_length() + 1          # 2^amax > lam_max : cell value 0
    bmax = 1
    while 3 ** bmax <= lam_max: bmax += 1
    bmax += 1
    # R[a][b] = min total of rows b, b-1, ..., 0 with alpha(b) >= a (nondecreasing downward, may stop)
    Rprev = [np.zeros(len(lams), dtype=np.int64) for _ in range(amax + 2)]   # b = -1
    best = np.full(len(lams), 10**9, dtype=np.int64)
    arg = np.zeros((len(lams), 2), dtype=np.int64)
    for b in range(0, bmax + 1):
        # corner at (a1, b) uses rows below: Rprev[a1+1]
        for a1 in range(0, amax + 1):
            val = q.vec(lams // (2 ** a1 * 3 ** b)) + Rprev[min(a1 + 1, amax + 1)]
            upd = val < best
            best = np.where(upd, val, best); arg[upd] = (a1, b)
        Rcur = [None] * (amax + 2)
        run = np.zeros(len(lams), dtype=np.int64)          # a' = amax+1 : row empty, value 0 + Rprev
        Rcur[amax + 1] = np.minimum(0, Rprev[amax + 1])
        run = Rprev[amax + 1].copy()
        for a in range(amax, -1, -1):
            cand = r.vec(lams // (2 ** a * 3 ** b)) + Rprev[a]
            run = np.minimum(run, cand)
            Rcur[a] = np.minimum(0, run)
        Rprev = Rcur
    return best, arg
if __name__ == "__main__":
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    worst = 10**9
    step = 200000
    for s in range(lo, hi + 1, step):
        lams = np.arange(s, min(hi, s + step - 1) + 1)
        best, arg = vmin(lams)
        i = int(best.argmin())
        if best[i] < worst:
            worst = int(best[i]); print("new min %d at lam=%d corner(a,b)=%s" % (worst, lams[i], arg[i].tolist()), flush=True)
    print("range [%d,%d]: minimum of (quadrant + rows) over all staircases = %d" % (lo, hi, worst))
