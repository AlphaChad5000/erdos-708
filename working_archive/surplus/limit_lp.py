"""limit_lp.py -- the large-X limit of the counting-only certificate for (HS) (heuristic model, not a proof).
As X -> infinity (p fixed) the unknowns eps_m of shell_lp.py become a function eps(y), y = m/X, and per unit of
'density of smooth numbers' (number of p-smooth m per unit of log m):
   D / density  ->  log c  +  min  integral M(y) eps(y) dy/y ,      c = L/X,   M(y) = sum_{d | primorial, d < y} mu(d),
   subject to 0 <= eps <= 1 and  sum_{d | primorial} mu(d) eps(d y) >= -Phi_p(floor(c/y))   for every y  (cell counts >= 0).
Discretised on a grid in log y with the logs of the primes rounded to the grid.
Usage: python limit_lp.py p step c1,c2,..."""
import sys, math, numpy as np, time
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
p = int(sys.argv[1]); step = float(sys.argv[2]); cs = [float(a) for a in sys.argv[3].split(",")]
PR = [q for q in range(2, p) if all(q % d for d in range(2, int(q ** .5) + 1))]
kr = [round(math.log(r) / step) for r in PR]
sq = [(0, 1)]
for k in kr: sq += [(a + k, -s) for a, s in sq]          # (grid shift of d, mu(d))
W = sum(kr)                                              # grid length of the primorial
rough = [t for t in range(1, 100000) if all(t % r for r in PR)]
# grid index i <-> log y in [i*step, (i+1)*step);   variables i in [-W, 2W],  cells i in [-W, W)
off = W; nv = 3 * W + 1
shifts = np.array([a for a, s in sq]); sgn = np.array([s for a, s in sq])
Mgrid = np.zeros(nv)
for i in range(0, W + 1):                                # y = e^{(i+1/2) step} : count divisors with shift <= i
    Mgrid[i + off] = sgn[shifts <= i].sum()
cells = np.arange(-W, W)
rows = np.repeat(np.arange(len(cells)), len(sq)); cols = (cells[:, None] + shifts[None, :] + off).ravel()
dat = np.tile(-sgn.astype(float), len(cells))
A = coo_matrix((dat, (rows, cols)), shape=(len(cells), nv)).tocsr()
print("p=%d step=%g: %d unknowns, %d constraints; integral of M^- = %.3f (crude threshold e^I = %.4g)"
      % (p, step, nv, len(cells), -Mgrid[Mgrid < 0].sum() * step, math.exp(-Mgrid[Mgrid < 0].sum() * step)), flush=True)
CARRY = "carry" in sys.argv
def smooth_upto(n):
    xs = [(1, 0)]
    for r, k in zip(PR, kr):
        new = []
        for x, sh in xs:
            y, t = x, sh
            while y <= n: new.append((y, t)); y *= r; t += k
        xs = new
    return [(x, sh) for x, sh in xs if x > 1]
for c in cs:
    t0 = time.time()
    ymid = np.exp((cells + 0.5) * step)
    rhs = np.array([float(sum(1 for t in rough if t <= c / y)) if y <= c else 0.0 for y in ymid])
    Aall, ball = A, rhs
    if CARRY:
        r2 = []; c2 = []; d2 = []; nrow = 0
        sm = smooth_upto(int(c) + 2)
        for i in range(-W, 2 * W + 1):
            y = math.exp((i + 0.5) * step)
            if y > c: continue
            n = int(c / y)
            for sv, sh in sm:
                j = i + sh
                if j > 2 * W: continue
                if n % sv == 0:   r2 += [nrow, nrow]; c2 += [j + off, i + off]; d2 += [1.0, -1.0]; nrow += 1      # eps(sy) <= eps(y)
                elif (n + 1) % sv == 0: r2 += [nrow, nrow]; c2 += [i + off, j + off]; d2 += [1.0, -1.0]; nrow += 1  # eps(sy) >= eps(y)
        from scipy.sparse import vstack
        Aall = vstack([A, coo_matrix((d2, (r2, c2)), shape=(nrow, nv)).tocsr()]); ball = np.concatenate([rhs, np.zeros(nrow)])
    res = linprog(Mgrid * step, A_ub=Aall, b_ub=ball, bounds=(0, 1), method="highs")
    print("   L/X=%g: log c = %.3f   LP minimum = %.3f   margin = %.3f   (used %.0f%% of the allowance)  [%.0fs]"
          % (c, math.log(c), res.fun, math.log(c) + res.fun, -100 * res.fun / math.log(c), time.time() - t0), flush=True)
