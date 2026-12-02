"""relaxed.py -- is (HS) a consequence of counting facts alone?
Relaxed model of a window of length L (no arithmetic of the position x):
  unknowns n_m >= 0 for p-smooth m (exponents capped just above L) = number of window elements with p-smooth part m;
  for every p-smooth d:  floor(L/d) <= sum_{d | m} n_m <= floor(L/d) + 1,   and  sum_m n_m = L.
  option 'carry': also  N(d) - (r-1) <= r N(dr) <= N(d) + (r-1)  for every prime r < p   (N(dr) is N(d)/r rounded up or down).
LP: minimise  sum_{m > X} n_m.   (HS) holds in the model iff the minimum is >= Src = #{u <= L : u not p-smooth, m_p(u) > X}.
Usage: python relaxed.py p LMIN LMAX [carry] [int]"""
import sys, itertools, numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
p = int(sys.argv[1]); LMIN = int(sys.argv[2]); LMAX = int(sys.argv[3])
CARRY = "carry" in sys.argv; INT = "int" in sys.argv
PR = [q for q in range(2, p) if all(q % d for d in range(2, int(q ** .5) + 1))]
def model(L):
    K = []
    for r in PR:
        k = 0
        while r ** (k + 1) <= L: k += 1
        K.append(k + 1)
    cells = list(itertools.product(*[range(k + 1) for k in K]))
    idx = {c: i for i, c in enumerate(cells)}
    E = np.array(cells)
    val = np.array([float(np.prod([float(r) ** a for r, a in zip(PR, c)])) for c in cells])
    capped = np.array([any(a == k for a, k in zip(c, K)) for c in cells])
    A = (E[None, :, :] >= E[:, None, :]).all(axis=2).astype(float)       # A[d, m] = 1 if d | m (capped)
    fl = np.array([0 if capped[i] else L // int(round(val[i])) for i in range(len(cells))], dtype=float)
    rows = [A, -A]; rhs = [fl + 1, -fl]
    if CARRY:
        for i, c in enumerate(cells):
            for t, r in enumerate(PR):
                if c[t] < K[t]:
                    j = idx[tuple(a + (1 if s == t else 0) for s, a in enumerate(c))]
                    rows.append((r * A[j] - A[i])[None, :]); rhs.append(np.array([r - 1.0]))
                    rows.append((A[i] - r * A[j])[None, :]); rhs.append(np.array([r - 1.0]))
    return cells, val, capped, np.vstack(rows), np.concatenate(rhs), A[idx[tuple([0] * len(PR))]]
worst = None; viol = 0; ncase = 0
for L in range(LMIN, LMAX + 1):
    cells, val, capped, Aub, bub, ones = model(L)
    mu = np.ones(L + 1, dtype=np.int64); rest = np.arange(L + 1)
    for r in PR:
        for _ in range(40):
            d = (rest % r == 0) & (rest > 0)
            if not d.any(): break
            rest[d] //= r; mu[d] *= r
    nons = rest > 1
    Xs = sorted(set(int(v) for v in mu[1:][nons[1:]]))
    for Xv in Xs:
        X = Xv - 0.5
        src = int((nons[1:] & (mu[1:] > X)).sum())
        if src == 0: continue
        cost = ((val > X) | capped).astype(float)
        if INT:
            res = milp(cost, constraints=[LinearConstraint(Aub, -np.inf, bub), LinearConstraint(ones[None, :], L, L)],
                       integrality=np.ones(len(cells)), bounds=Bounds(0, np.inf))
        else:
            res = linprog(cost, A_ub=Aub, b_ub=bub, A_eq=ones[None, :], b_eq=[L], bounds=(0, None), method="highs")
        if res.status != 0: print("solver status", res.status, L, X); continue
        ncase += 1; sl = res.fun - src
        if worst is None or sl < worst[0]: worst = (round(sl, 4), L, X, round(res.fun, 4), src)
        if sl < -1e-6:
            viol += 1
            if viol <= 5:
                nz = [(int(round(val[i])) if not capped[i] else "cap%s" % (cells[i],), round(res.x[i], 3)) for i in np.nonzero(res.x > 1e-9)[0]]
                print("   VIOLATION in the model: L=%d X=%.1f  min=%.3f < Src=%d ; cells: %s" % (L, X, res.fun, src, nz[:40]))
print("p=%d L=%d..%d %s%s: %d cases, violations of (HS) in the relaxed model: %d, smallest (min - Src): %s"
      % (p, LMIN, LMAX, "carry " if CARRY else "", "integer" if INT else "fractional", ncase, viol, worst))
