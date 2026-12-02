# Referee 6: vectorised (numpy, multi-word bitmask) screening of many windows of one length M.
# screen(M, xs) returns the x for which a static-order greedy matching of K = {k : |N(k)| <= 23} fails;
# those are then decided exactly by r6lib.check_window.  Greedy success proves that K is matchable,
# hence that there is no Hall violator with |N(X)| <= 23 in that window.
import numpy as np
import r6lib

CAP = 23
_SETUP = {}

def setup(M):
    s = _SETUP.get(M)
    if s is not None:
        return s
    W = (M + 63) // 64
    half = M // 2
    tabs = {}
    for d in range(1, half + 1):
        t = np.zeros((d, W), dtype=np.uint64)
        for i in range(M):
            r = (-(i + 1)) % d
            t[r, i >> 6] |= np.uint64(1 << (i & 63))
        tabs[d] = t
    ks = []
    for k in range(2, M + 1):
        fs = r6lib.pf(k)
        if fs[-1] > CAP:
            continue
        facets = sorted(set(k // p for p in fs))
        if any(M // d >= CAP + 1 for d in facets):
            continue
        ks.append((k, facets))
    ks.sort(key=lambda kf: sum(M / d for d in kf[1]))
    s = _SETUP[M] = (W, tabs, ks)
    if len(_SETUP) > 6:
        _SETUP.pop(next(iter(_SETUP)))
    return s

def screen(M, xs):
    """xs: int64 array (non-negative). returns (indices where greedy fails, max |K|)."""
    W, tabs, ks = setup(M)
    C = len(xs)
    need = sorted(set(d for _, f in ks for d in f))
    A = {}
    for d in need:
        A[d] = tabs[d][xs % d]            # (C, W)
    one = np.uint64(1)
    zero = np.uint64(0)
    used = np.zeros((C, W), dtype=np.uint64)
    fail = np.zeros(C, dtype=bool)
    ncand = np.zeros(C, dtype=np.int32)
    for k, facets in ks:
        nb = A[facets[0]]
        for d in facets[1:]:
            nb = nb | A[d]
        deg = np.bitwise_count(nb).sum(axis=1) if W > 1 else np.bitwise_count(nb[:, 0])
        incl = deg <= CAP
        if not incl.any():
            continue
        ncand += incl
        found = np.zeros(C, dtype=bool)
        for w in range(W):
            avail = nb[:, w] & ~used[:, w]
            pick = avail & (~avail + one)
            pick = np.where(incl & ~found, pick, zero)
            used[:, w] |= pick
            found |= (avail != zero)
        fail |= incl & ~found
    return np.nonzero(fail)[0], int(ncand.max()) if C else 0

def check_many(M, xs):
    """returns (n_windows, n_greedy_fail, violators list, max|K|)"""
    idx, kmax = screen(M, xs)
    viol = []
    for j in idx:
        x = int(xs[j])
        v = r6lib.check_window(M, x, CAP)
        if v is not None:
            viol.append((M, x, v))
    return len(xs), len(idx), viol, kmax
