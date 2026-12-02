import sys, math
from ds2 import *
M = int(sys.argv[1]); mode = sys.argv[2]
if mode == "centre":
    pos = int(sys.argv[3]) if len(sys.argv) > 3 else (M + 1) // 2
    x = centre_shift_exact(M, pos)
else:
    from split_assign import tight_shift
    import random
    x = tight_shift(M, random.Random(int(sys.argv[3])))
    pos = None
# stage 1: t*
v, st, sol = solve_ds2(M, x)
print("M", M, "mode", mode, "t* =", v)
# stage 2: minimise total mass subject to row sums <= 2 : re-solve with objective total and explicit row caps
def solve_min_mass(M, x, cap=2.0):
    rows = list(range(2, M + 1)); I0 = x + 1
    qs = prime_powers_upto(M)
    ks, bs = [], []
    for k in rows:
        seen = set()
        for p, e in factor(k):
            first = ((I0 + p - 1) // p) * p
            for b in range(first, x + M + 1, p):
                if b not in seen:
                    seen.add(b); ks.append(k); bs.append(b)
    nv = len(ks)
    R, C, V, ub = [], [], [], []
    r = 0
    for q in qs:
        byk, byb = {}, {}
        for i in range(nv):
            if ks[i] % q == 0 and bs[i] % q == 0:
                byk.setdefault(ks[i], []).append(i); byb.setdefault(bs[i], []).append(i)
        for k in rows:
            if k % q == 0:
                for i in byk.get(k, []):
                    R.append(r); C.append(i); V.append(-1.0)
                ub.append(-1.0); r += 1
        for b, lst in byb.items():
            for i in lst:
                R.append(r); C.append(i); V.append(1.0)
            ub.append(1.0); r += 1
    byk = {}
    for i, k in enumerate(ks): byk.setdefault(k, []).append(i)
    for k, lst in byk.items():
        for i in lst:
            R.append(r); C.append(i); V.append(1.0)
        ub.append(cap); r += 1
    A = csr_matrix((V, (R, C)), shape=(r, nv))
    res = linprog(np.ones(nv), A_ub=A, b_ub=np.array(ub), bounds=[(0, None)] * nv, method="highs-ds")
    return res, ks, bs
res, ks, bs = solve_min_mass(M, x)
print("min total mass with row sums <= 2:", round(res.fun, 4), " (M-1 =", M - 1, ")")
rows = {}
for i, u in enumerate(res.x):
    if u > 1e-7:
        rows.setdefault(ks[i], []).append((bs[i] - x, round(u, 3), math.gcd(ks[i], bs[i])))
frac = 0
for k in sorted(rows):
    lst = sorted(rows[k])
    tot = sum(u for _, u, _ in lst)
    if any(abs(u - 1) > 1e-6 for _, u, _ in lst): frac += 1
    desc = "  ".join(f"pos{p}{'' if pos is None else '(t=%+d)' % (p - pos)}:w{u}:g{g}" for p, u, g in lst)
    print(f"k={k:3d} mass={tot:.2f}  {desc}")
print("rows with a non-integral weight:", frac)
