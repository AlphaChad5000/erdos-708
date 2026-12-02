"""Lemma H, every window position.

Lemma H: p prime, H a set of primes below p, L >= 1, J = L consecutive positive integers:
   #{c in J : some prime of H divides c} >= #{u <= L : some prime of H divides u, P+(u) >= p}.

The left side depends only on x mod prod(H) (J = {x+1..x+L}); x in [0, prod H) covers every window.
The right side decreases when p grows, so the smallest admissible p (next prime after max H) is the
strongest instance; we test that p (and, as a check of monotonicity, also every prime p up to 60).

Reduction in L (proved in the report): with N = #H-divisible per period P = prod H,
deficit(L) := #{u<=L: H-div} - min_x count_x(L) satisfies deficit(kP + r) = deficit(r), while the
allowed slack s(L) = #{u <= L: H-div, P+(u) < p} is non-decreasing; so L in [1, P-1] covers all L.
We also check directly up to L = 3P for the small sets, as a check of the reduction.

usage: python lemmaH_exhaustive.py PMAX  [extra]
"""
import sys, time, itertools
import numpy as np
from common16 import primes_upto, next_prime, Pplus_array_fast

LOG = None


def log(*a):
    s = " ".join(str(v) for v in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def min_window_counts(f, P, Lmax):
    """f: 0/1 array indexed 1..(P+Lmax) (f[0] unused=0). returns mins[L] for L=0..Lmax over x in [0,P)."""
    pref = np.concatenate(([0], np.cumsum(f[1:]))).astype(np.int64)  # pref[t] = sum_{c<=t} f[c]
    mins = np.zeros(Lmax + 1, dtype=np.int64)
    xs = np.arange(P)
    base = pref[xs]
    chunk = max(1, min(Lmax, 4_000_000 // max(P, 1)))
    L = 1
    while L <= Lmax:
        Ls = np.arange(L, min(Lmax, L + chunk - 1) + 1)
        vals = pref[xs[None, :] + Ls[:, None]] - base[None, :]
        mins[Ls] = vals.min(axis=1)
        L = Ls[-1] + 1
    return mins


def run_set(H, Lmax, Pplus, primes_small, check_all_p=False):
    P = 1
    for q in H:
        P *= q
    N = P + Lmax + 1
    c = np.arange(N + 1)
    f = np.zeros(N + 1, dtype=np.int64)
    for q in H:
        f[q::q] = 1
    f[0] = 0
    mins = min_window_counts(f, P, Lmax)
    # right side for p = next prime
    hdiv = f[: Lmax + 1].copy()  # H-divisible indicator for u <= Lmax (periodic, same f)
    res = []
    plist = [next_prime(max(H))]
    if check_all_p:
        plist = [q for q in primes_small if q > max(H)]
    worst = None
    for p in plist:
        rough = (Pplus[: Lmax + 1] >= p).astype(np.int64)
        rhs = np.cumsum(hdiv * rough)
        slack = mins[1:] - rhs[1:]
        k = int(np.argmin(slack))
        sm = int(slack[k])
        nfail = int((slack < 0).sum())
        nzero = int((slack == 0).sum())
        # cases with rhs>0 and slack 0 are the interesting tight ones
        nzero_pos = int(((slack == 0) & (rhs[1:] > 0)).sum())
        # relative tightness among rhs>0
        pos = rhs[1:] > 0
        if pos.any():
            ratio = (rhs[1:][pos] / mins[1:][pos]).max()
        else:
            ratio = 0.0
        # used fraction of the allowance: deficit(L) / s(L), s(L) = #{u<=L: H-div, P+(u) < p}
        hcum = np.cumsum(hdiv)
        deficit = hcum[1:] - mins[1:]
        s_allow = hcum[1:] - rhs[1:]
        okk = (s_allow > 0) & (rhs[1:] > 0)  # only instances where the right side is positive
        used = float((deficit[okk] / s_allow[okk]).max()) if okk.any() else 0.0
        kk = int(np.argmax(np.where(okk, deficit / np.maximum(s_allow, 1), -1.0))) + 1
        res.append((p, sm, k + 1, nfail, nzero, nzero_pos, float(ratio), used, kk))
    return P, res


def main():
    global LOG
    PMAX = int(sys.argv[1])
    tag = sys.argv[2] if len(sys.argv) > 2 else ""
    LOG = open(f"lemmaH_exhaustive{tag}.log", "w")
    t0 = time.time()
    primes = primes_upto(60)
    PP = Pplus_array_fast(4 * PMAX + 10, None)
    # all nonempty subsets of primes < 50 with product <= PMAX
    cands = [q for q in primes if q < 50]
    sets = []

    def rec(start, prod, cur):
        if cur:
            sets.append(tuple(cur))
        for j in range(start, len(cands)):
            if prod * cands[j] > PMAX:
                break
            rec(j + 1, prod * cands[j], cur + [cands[j]])

    rec(0, 1, [])
    log(f"Lemma H exhaustive: {len(sets)} sets H of primes < 50 with prod H <= {PMAX}")
    total_windows = 0
    total_fail = 0
    tight_pos = 0
    worst_ratio = (0, None)
    min_slack_pos = (10 ** 9, None)
    worst_used = (0.0, None)
    for H in sets:
        P = 1
        for q in H:
            P *= q
        Lmax = max(1, P - 1)
        if P <= 400:
            Lmax = 3 * P  # direct check beyond one period
        Pv, res = run_set(H, Lmax, PP, primes, check_all_p=(P <= 2000))
        total_windows += P * Lmax
        for (p, sm, kL, nfail, nzero, nzpos, ratio, used, kk) in res:
            total_fail += nfail
            if p == next_prime(max(H)):
                tight_pos += nzpos
                if ratio > worst_ratio[0]:
                    worst_ratio = (ratio, (H, p))
                if used > worst_used[0]:
                    worst_used = (used, (H, p, kk))
            if nfail:
                log("FAIL", H, "p", p, "min slack", sm, "at L", kL, "nfail", nfail)
    log(f"windows (H, L, x) checked: {total_windows}")
    log(f"failures: {total_fail}")
    log(f"(H, L) with RHS > 0 and slack 0 (p = next prime): {tight_pos}")
    log(f"largest RHS/LHSmin (p = next prime): {worst_ratio}")
    log(f"largest deficit(L)/s(L) among (H,L) with RHS > 0 (fraction of the allowance used; <= 1 means Lemma H holds): {worst_used}")
    log(f"time {time.time() - t0:.1f}s")
    LOG.close()


if __name__ == "__main__":
    main()
