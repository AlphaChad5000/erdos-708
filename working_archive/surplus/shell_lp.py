"""shell_lp.py -- best 'counting-only' certificate for (HS), restricted to where it matters.
D = A + sum_{m} c(m) eps_m,  c(m) = sum_{d | rad m, d < m/X} mu(d)  (zero unless X < m <= X*primorial).
Facts used about a window of length L (nothing about its position):
   0 <= eps_d <= 1 for every p-smooth d  (eps_d = number of multiples of d in J, minus floor(L/d));
   every cell count is >= 0:   sum_T (-1)^|T| eps_{m prod T}  >=  - #{u <= L : m_p(u) = m}      (T over sets of primes < p).
LP: minimise sum c(m) eps_m over these constraints (cells X/primorial < m <= X*primorial).  (HS) holds if A + min >= 0.
Usage: python shell_lp.py p X c1,c2,...        (L = c*X)"""
import sys, bisect, itertools, numpy as np, time
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
p = int(sys.argv[1]); X = int(sys.argv[2]); cs = [float(a) for a in sys.argv[3].split(",")]
PR = [q for q in range(2, p) if all(q % d for d in range(2, int(q ** .5) + 1))]
PRIM = int(np.prod(PR))
def smooth(lo, hi):
    xs = [1]
    for r in PR:
        new = []
        for x in xs:
            y = x
            while y <= hi: new.append(y); y *= r
        xs = new
    return sorted(x for x in xs if x > lo)
sqf = [(1, 1)]
for r in PR: sqf += [(d * r, -s) for d, s in sqf]
t0 = time.time()
U = X * PRIM * PRIM
var = smooth(X // PRIM, U); vid = {d: i for i, d in enumerate(var)}
cells = [m for m in var if m <= X * PRIM]
cvec = np.zeros(len(var))
for m in var:
    if X < m <= X * PRIM:
        cvec[vid[m]] = sum(s for d, s in sqf if m % d == 0 and d * X < m)
rows = []; cols = []; dat = []
for i, m in enumerate(cells):
    for d, s in sqf:
        rows.append(i); cols.append(vid[m * d]); dat.append(-float(s))      # -(eta_m) <= n_m(L)
Mneg = coo_matrix((dat, (rows, cols)), shape=(len(cells), len(var))).tocsr()
allsm = smooth(0, int(max(cs) * X) + 1)
divs = np.array([d for d, s in sqf], dtype=np.int64); sgn = np.array([s for d, s in sqf], dtype=np.int64)
def Phi(y): return int((sgn * (y // divs)).sum())          # rough numbers up to y (1 counted)
print("p=%d X=%d: %d unknowns, %d cell constraints, sum c^- = %d  [setup %.0fs]" % (p, X, len(var), len(cells), int(-cvec[cvec < 0].sum()), time.time() - t0), flush=True)
for c in cs:
    L = int(c * X); t1 = time.time()
    A = bisect.bisect_right(allsm, L) - bisect.bisect_right(allsm, X)
    src = sum(Phi(L // m) - 1 for m in allsm if X < m <= L)
    rhs = np.array([float(Phi(L // m)) if m <= L else 0.0 for m in cells])
    res = linprog(cvec, A_ub=Mneg, b_ub=rhs, bounds=(0, 1), method="highs")
    print("   L/X=%g L=%d: Src=%d  allowance A=%d  LP minimum of sum c*eps = %.2f  ->  D >= %.2f  %s  [%.0fs]"
          % (c, L, src, A, res.fun, A + res.fun, "OK" if A + res.fun >= -1e-6 else "NOT COVERED", time.time() - t1), flush=True)
