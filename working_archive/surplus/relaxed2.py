"""relaxed2.py -- the relaxed model of relaxed.py in sparse form (unknowns y_d = number of multiples of d).
  floor(L/d) <= y_d <= floor(L/d) + 1,  y_1 = L,  and every cell count  n_m = sum_T (-1)^|T| y_{m prod T} >= 0.
  Minimise #{elements with p-smooth part > X} = sum_{m > X} n_m ; compare with Src.
Usage: python relaxed2.py p L1,L2,...  [maxX]      (all thresholds X, or only the maxX largest source counts)"""
import sys, itertools, numpy as np, time
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
p = int(sys.argv[1]); Ls = [int(a) for a in sys.argv[2].split(",")]
PR = [q for q in range(2, p) if all(q % d for d in range(2, int(q ** .5) + 1))]; k = len(PR)
def build(L):
    K = []
    for r in PR:
        e = 0
        while r ** (e + 1) <= L: e += 1
        K.append(e + 1)
    shape = tuple(x + 1 for x in K); ncell = int(np.prod(shape))
    E = np.indices(shape).reshape(k, -1).T                     # exponent vectors
    stride = np.array([int(np.prod(shape[i + 1:])) for i in range(k)])
    ids = E @ stride
    val = np.prod(np.array(PR, dtype=float)[None, :] ** E, axis=1)
    capped = (E == np.array(K)[None, :]).any(axis=1)
    fl = np.where(capped, 0, np.floor(L / val + 1e-9)).astype(float)
    rows = []; cols = []; dat = []
    for T in itertools.product([0, 1], repeat=k):
        T = np.array(T)
        ok = ((E + T) <= np.array(K)[None, :]).all(axis=1) & ~((E == np.array(K)[None, :]) & (T[None, :] == 1)).any(axis=1)
        r_ = ids[ok]; c_ = ((E[ok] + T) @ stride)
        rows.append(r_); cols.append(c_); dat.append(np.full(len(r_), (-1.0) ** int(T.sum())))
    M = coo_matrix((np.concatenate(dat), (np.concatenate(rows), np.concatenate(cols))), shape=(ncell, ncell)).tocsr()  # n = M y
    return K, E, val, capped, fl, M
for L in Ls:
    t0 = time.time()
    K, E, val, capped, fl, M = build(L)
    mu = np.ones(L + 1, dtype=np.int64); rest = np.arange(L + 1)
    for r in PR:
        for _ in range(40):
            d = (rest % r == 0) & (rest > 0)
            if not d.any(): break
            rest[d] //= r; mu[d] *= r
    nons = rest > 1
    Xs = sorted(set(int(v) for v in mu[1:][nons[1:]]))
    if len(sys.argv) > 3: Xs = Xs[:: max(1, len(Xs) // int(sys.argv[3]))]
    lo = fl.copy(); hi = fl + 1; lo[0] = hi[0] = L
    worst = None; viol = 0
    for Xv in Xs:
        X = Xv - 0.5
        src = int((nons[1:] & (mu[1:] > X)).sum())
        w = ((val > X) | capped).astype(float)
        cost = M.T @ w                                           # objective in y
        res = linprog(cost, A_ub=-M, b_ub=np.zeros(M.shape[0]), bounds=np.stack([lo, hi], axis=1), method="highs")
        if res.status != 0: print("status", res.status); continue
        sl = res.fun - src
        if worst is None or sl < worst[0]: worst = (round(sl, 3), X, round(res.fun, 3), src)
        if sl < -1e-6: viol += 1
    print("p=%d L=%d cells=%d thresholds=%d: violations in the relaxed model %d; smallest (min - Src) = %s  [%.0fs]"
          % (p, L, M.shape[0], len(Xs), viol, worst, time.time() - t0), flush=True)
