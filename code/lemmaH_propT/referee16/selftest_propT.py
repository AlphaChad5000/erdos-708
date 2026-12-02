"""Cross-check of the vectorised Prop T machinery (propT_lib) against plain loops with exact
rational arithmetic (weights in multiples of 1/12), for random weights, M and x.
Checks: [C2] identity term by term ((p,j) inner sums), the Case A/B source sums, (*) values.
"""
import random
from fractions import Fraction as F
import numpy as np
from propT_lib import Entries, ell
from common16 import factor_trial, primes_upto

rng = random.Random(7)
N = 20000
E = Entries(N)
primes = primes_upto(N)
out = open("selftest_propT.log", "w")


def lF(s, z):
    return max(s + z - 1, F(0)) - max(s - 1, F(0))


bad = 0
cases = 0
for it in range(300):
    Z = rng.choice([5, 11, 30, 100])
    zd = {q: F(rng.randint(0, 12), 12) for q in primes if q <= Z}
    zarr = np.zeros(N + 1)
    for q, v in zd.items():
        zarr[q] = float(v)
    M = rng.randint(8, 400)
    x = rng.randint(0, N - M - 1)
    zq = lambda q: zd.get(q, F(0))
    # direct RHS and [C2] inner sums
    rhs = F(0)
    T = {}
    for b in range(x + 1, x + M + 1):
        fs = factor_trial(b)
        wb = sum((zq(q) for q in fs), F(0))
        rhs += max(wb - 1, F(0))
    for p in [q for q in primes if q <= x + M]:
        j = 1
        while p ** j <= x + M:
            s = F(0)
            for b in range(x + 1, x + M + 1):
                if b % p ** j == 0:
                    c = b // p ** j
                    wlt = sum((zq(q) for q in factor_trial(c) if q < p), F(0))
                    s += lF(wlt + (j - 1) * zq(p), zq(p))
            if s != 0:
                T[(p, j)] = s
            j += 1
    if sum(T.values(), F(0)) != rhs:
        bad += 1
    # vectorised
    qq, ee, tm, sg, direct = E.c2_terms(x, M, zarr)
    if abs(direct - float(rhs)) > 1e-9 or abs(tm.sum() - float(rhs)) > 1e-9:
        bad += 1
    for (p, j), s in T.items():
        v = tm[(qq == p) & (ee == j)].sum()
        if abs(v - float(s)) > 1e-9:
            bad += 1
    # LHS parts
    exc = F(0)
    A = {}
    B = {}
    for k in range(2, M + 1):
        fs = factor_trial(k)
        if len(fs) != 3:
            continue
        r1, r2, r3 = fs
        exc += max(zq(r1) + zq(r2) + zq(r3) - 2, F(0))
        t = lF(zq(r1), zq(r2))
        if r1 == r2:
            A[r2] = A.get(r2, F(0)) + t
        else:
            B[r2] = B.get(r2, F(0)) + t
    excess, ltsum, Ap, Bp, nA, det = E.lhs_parts(M, zarr)
    if abs(excess - float(exc)) > 1e-9:
        bad += 1
    for p, v in A.items():
        if abs(Ap[p] - float(v)) > 1e-9:
            bad += 1
        if T.get((p, 2), F(0)) < v:
            bad += 1000
    for p, v in B.items():
        if abs(Bp[p] - float(v)) > 1e-9:
            bad += 1
        if T.get((p, 1), F(0)) < v:
            bad += 1000
    if rhs < exc:
        bad += 1000
    cases += 1
s = f"selftest_propT: {cases} random (z, M, x) with exact arithmetic; mismatches/failures: {bad}"
print(s)
out.write(s + "\n")
out.close()
