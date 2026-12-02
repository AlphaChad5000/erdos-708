"""Aligned split assignment: part d of a may only be placed at the aligned
multiple  x + a - (x mod d)  (the k-th multiple of d in the window when a is
the k-th multiple of d in [1,M]).  Each a chooses a coprime split {d, e};
capacity: for every window element b and prime p, total v_p of parts placed at
b is at most v_p(b).  We test fractional (LP) and integral (MILP) feasibility."""
import sys, random, math
from lib708 import *
from split_assign import splits_of, tight_shift

def build_aligned(A, x):
    A = sorted(A)
    tv = {}
    nvar = 0
    for a in A:
        for sp in splits_of(a, True):
            tv[(a, sp)] = nvar; nvar += 1
    rows, cols, vals = [], [], []
    for r, a in enumerate(A):
        for sp in splits_of(a, True):
            rows.append(r); cols.append(tv[(a, sp)]); vals.append(1.0)
    Aeq = csr_matrix((vals, (rows, cols)), shape=(len(A), nvar)); beq = np.ones(len(A))
    cap = {}
    for (a, sp), ti in tv.items():
        for d in sp:
            if d == 1: continue
            b = x + a - (x % d)
            for p, e in factor(d):
                cap.setdefault((b, p), []).append((ti, e))
    rows, cols, vals, ub = [], [], [], []
    r2 = 0
    for (b, p), lst in cap.items():
        acc = {}
        for ti, e in lst:
            acc[ti] = acc.get(ti, 0) + e
        for ti, e in acc.items():
            rows.append(r2); cols.append(ti); vals.append(float(e))
        ub.append(float(vp(b, p))); r2 += 1
    Aub = csr_matrix((vals, (rows, cols)), shape=(r2, nvar)); bub = np.array(ub)
    return nvar, Aeq, beq, Aub, bub, tv

def frac(A, x):
    nvar, Aeq, beq, Aub, bub, tv = build_aligned(A, x)
    res = linprog(np.zeros(nvar), A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * nvar, method="highs")
    return res.status == 0

def integ(A, x, tl=60):
    nvar, Aeq, beq, Aub, bub, tv = build_aligned(A, x)
    res = milp(np.zeros(nvar), constraints=[LinearConstraint(Aeq, beq, beq), LinearConstraint(Aub, -np.inf, bub)],
               integrality=np.ones(nvar), bounds=Bounds(0, 1), options={"time_limit": tl})
    if res.status == 0 and res.x is not None: return True
    if res.status == 2: return False
    return None

if __name__ == "__main__":
    rng = random.Random(int(sys.argv[1]))
    mode = sys.argv[2]
    tot = fr_bad = in_bad = 0
    ex = None
    for trial in range(int(sys.argv[3])):
        M = rng.randrange(int(sys.argv[4]), int(sys.argv[5]) + 1)
        if mode == "dense_tight":
            A = list(range(2, M + 1)); x = tight_shift(M, rng)
        elif mode == "dense_random":
            A = list(range(2, M + 1)); x = random_shift(M, rng)
        else:
            n = rng.randrange(2, max(3, M // 3))
            A = rng.sample(range(2, M + 1), n) + [M]; x = random_shift(M, rng)
        f = frac(A, x)
        tot += 1
        if not f:
            fr_bad += 1
            if ex is None: ex = (sorted(set(A)), x)
        else:
            i = integ(A, x, 20)
            if i is False: in_bad += 1
    print(f"mode={mode} M in [{sys.argv[4]},{sys.argv[5]}]: {tot} instances; aligned fractional infeasible: {fr_bad}; fractional ok but integral infeasible: {in_bad}")
    if ex: print("  first fractional-infeasible instance: A =", ex[0] if len(ex[0]) < 40 else f"[2..{ex[0][-1]}]", " x =", ex[1])
