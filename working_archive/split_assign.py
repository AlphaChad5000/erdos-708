"""Fractional and integral tests of the 'split assignment' statement
(Conjecture 5.x of Chen's paper on Erdos #708):

  for every A and window I = {x+1..x+max A} one can choose for each a in A a
  factorisation a = d1*d2 into coprime parts (d2 = 1 allowed) and assign each
  part d to an element beta(d) of I so that for every b in I and prime p
        sum_{parts d with beta(d) = b} v_p(d)  <=  v_p(b).

We test the LP relaxation (each a chooses a probability distribution over
splits and placements).  If the relaxation is infeasible, the integral
statement fails for that instance.  `coprime=False` also allows arbitrary
factorisations a = d*e.
"""
import sys, math, random, itertools
from lib708 import *


def divisors(a):
    ds = [1]
    for p, e in factor(a):
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return sorted(ds)


def splits_of(a, coprime=True):
    out = []
    for d in divisors(a):
        e = a // d
        if d < e:
            continue
        if coprime and math.gcd(d, e) != 1:
            continue
        out.append((d, e))
    return out


def build(A, x, coprime=True, integral=False):
    A = sorted(A)
    M = A[-1]
    I0 = x + 1
    nvar = 0
    tvars = {}   # (a, split) -> index
    uvars = {}   # (a, d, b) -> index
    for a in A:
        for sp in splits_of(a, coprime):
            tvars[(a, sp)] = nvar; nvar += 1
            for d in set(sp):
                if d == 1:
                    continue
                first = ((I0 + d - 1) // d) * d
                for b in range(first, x + M + 1, d):
                    uvars[(a, sp, d, b)] = nvar; nvar += 1
    # equality constraints
    rows, cols, vals, rhs = [], [], [], []
    r = 0
    for a in A:
        for sp in splits_of(a, coprime):
            rows.append(r); cols.append(tvars[(a, sp)]); vals.append(1.0)
        rhs.append(1.0); r += 1
    for (a, sp), ti in tvars.items():
        d, e = sp
        parts = [d] if e == 1 or False else [d, e]
        if d == e:  # non-coprime square split: the part d is used twice
            first = ((I0 + d - 1) // d) * d
            for b in range(first, x + M + 1, d):
                rows.append(r); cols.append(uvars[(a, sp, d, b)]); vals.append(1.0)
            rows.append(r); cols.append(ti); vals.append(-2.0)
            rhs.append(0.0); r += 1
            continue
        for part in parts:
            if part == 1:
                continue
            first = ((I0 + part - 1) // part) * part
            for b in range(first, x + M + 1, part):
                rows.append(r); cols.append(uvars[(a, sp, part, b)]); vals.append(1.0)
            rows.append(r); cols.append(ti); vals.append(-1.0)
            rhs.append(0.0); r += 1
    Aeq = csr_matrix((vals, (rows, cols)), shape=(r, nvar))
    beq = np.array(rhs)
    # capacity constraints
    cap = {}
    for (a, sp, d, b), ui in uvars.items():
        for p, e in factor(d):
            cap.setdefault((b, p), []).append((ui, e))
    rows, cols, vals, ub = [], [], [], []
    r2 = 0
    for (b, p), lst in cap.items():
        for ui, e in lst:
            rows.append(r2); cols.append(ui); vals.append(float(e))
        ub.append(float(vp(b, p))); r2 += 1
    Aub = csr_matrix((vals, (rows, cols)), shape=(r2, nvar))
    bub = np.array(ub)
    return nvar, Aeq, beq, Aub, bub, tvars, uvars


def fractional_feasible(A, x, coprime=True):
    nvar, Aeq, beq, Aub, bub, tv, uv = build(A, x, coprime)
    res = linprog(np.zeros(nvar), A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq,
                  bounds=[(0, None)] * nvar, method="highs")
    if res.status == 0:
        return True
    if res.status == 2:
        return False
    raise RuntimeError(res.message)


def integral_feasible(A, x, coprime=True, time_limit=120):
    nvar, Aeq, beq, Aub, bub, tv, uv = build(A, x, coprime)
    cons = [LinearConstraint(Aeq, beq, beq), LinearConstraint(Aub, -np.inf, bub)]
    res = milp(np.zeros(nvar), constraints=cons, integrality=np.ones(nvar),
               bounds=Bounds(0, 2), options={"time_limit": time_limit})
    if res.status == 0 and res.x is not None:
        return True
    if res.status == 2:
        return False
    return None


def tight_shift(M, rng, align_prob=0.0):
    """x with no carries when adding x and M in base p for every prime p <= M
    (so that the window has exactly the valuations of M! at every prime, the
    tightest possible supply), random among such x modulo p^(k+1)."""
    conds = []
    for p in primes_upto(M):
        digs = []
        m = M
        while m:
            digs.append(m % p); m //= p
        digs.append(0)
        r = 0
        if rng.random() >= align_prob:
            for i, dg in enumerate(digs):
                r += rng.randrange(0, p - dg) * p ** i
        conds.append((r, p ** len(digs)))
    x, mod = crt_shift(conds)
    return x


if __name__ == "__main__":
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    # dense instances: A = all of [2, M], tight windows
    for M in list(range(6, 41)):
        bad = 0
        tot = 0
        first_bad = None
        for rep in range(12):
            x = tight_shift(M, rng)
            A = list(range(2, M + 1))
            ok = fractional_feasible(A, x, coprime=True)
            tot += 1
            if not ok:
                bad += 1
                if first_bad is None:
                    first_bad = x
        print(f"M={M:3d}  A=[2,M]  tight windows: fractional split assignment infeasible in {bad}/{tot}"
              + (f"   e.g. x={first_bad}" if first_bad is not None else ""))
        sys.stdout.flush()
