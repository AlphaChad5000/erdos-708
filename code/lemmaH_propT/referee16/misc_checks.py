"""Small facts used in Sections 0-2, checked numerically.
1. ell(s,z) = (s+z-1)^+ - (s-1)^+ equals the measure of {theta in [1-z,1) : theta < s}  (s>=0, 0<=z<=1),
   0 <= ell <= z, ell non-decreasing in s; exact rational check on a grid and random floats.
2. K = L consecutive positive integers => K/d is a set of consecutive integers with >= floor(L/d) elements.
3. min(a, b+c) <= min(a,b) + c for c >= 0.
4. (w(a)-2)^+ <= ell(z1, z2) for a = r1 r2 r3 (any z1, z2, z3 in [0,1]); equality when z3 = 1.
5. Case B integrated form at the level of one theta: for sources u = r1 r3 and window J of I/p,
   integral over theta of #{c in J: w_<p(c) > theta} equals sum_c ell(w_<p(c), z_p) (Riemann sum check).
"""
import random
from fractions import Fraction as F

rng = random.Random(3)
out = open("misc_checks.log", "w")
bad = 0
n1 = 0


def ell(s, z):
    return max(s + z - 1, 0) - max(s - 1, 0)


def meas(s, z):
    # measure of [1-z, 1) intersect (-inf, s)
    lo, hi = 1 - z, min(F(1), s) if isinstance(s, F) else min(1.0, s)
    return max(hi - lo, 0)


for a in range(0, 61):
    for b in range(0, 21):
        s = F(a, 20)
        z = F(b, 20)
        n1 += 1
        if ell(s, z) != meas(s, z) or not (0 <= ell(s, z) <= z):
            bad += 1
        if ell(s + F(1, 20), z) < ell(s, z):
            bad += 1
for _ in range(100000):
    s = rng.random() * 3
    z = rng.random()
    n1 += 1
    if abs(ell(s, z) - meas(s, z)) > 1e-12:
        bad += 1
out.write(f"1. ell = measure, 0<=ell<=z, monotone: {n1} cases, failures {bad}\n")
bad2 = 0
n2 = 0
for _ in range(20000):
    x = rng.randint(0, 10 ** 6)
    L = rng.randint(1, 500)
    d = rng.randint(1, 600)
    K = range(x + 1, x + L + 1)
    Kd = [b // d for b in K if b % d == 0]
    n2 += 1
    if len(Kd) < L // d or any(Kd[i + 1] != Kd[i] + 1 for i in range(len(Kd) - 1)) or (Kd and Kd[0] < 1):
        bad2 += 1
out.write(f"2. K/d consecutive with >= floor(L/d) elements: {n2} cases, failures {bad2}\n")
bad3 = 0
for _ in range(100000):
    a, b, c = rng.random() * 5, rng.random() * 5, rng.random() * 5
    if min(a, b + c) > min(a, b) + c + 1e-12:
        bad3 += 1
out.write(f"3. min(a,b+c) <= min(a,b)+c: 100000 cases, failures {bad3}\n")
bad4 = 0
eq4 = 0
for i in range(0, 13):
    for j in range(0, 13):
        for k in range(0, 13):
            z1, z2, z3 = F(i, 12), F(j, 12), F(k, 12)
            lhs = max(z1 + z2 + z3 - 2, 0)
            if lhs > ell(z1, z2):
                bad4 += 1
            if k == 12 and lhs != ell(z1, z2):
                bad4 += 1
out.write(f"4. (w-2)^+ <= ell(z1,z2), equality at z3=1: 2197 exact cases, failures {bad4}\n")
# 5: Riemann check of the theta integral
bad5 = 0
for _ in range(2000):
    zp = rng.random()
    vals = [rng.random() * 2.5 for _ in range(rng.randint(1, 30))]
    exact = sum(ell(v, zp) for v in vals)
    K = 20000
    lo = 1 - zp
    tot = 0.0
    for t in range(K):
        th = lo + (t + 0.5) * zp / K
        tot += sum(1 for v in vals if v > th)
    tot *= zp / K
    if abs(tot - exact) > 1e-3 * (1 + len(vals)):
        bad5 += 1
out.write(f"5. theta-integral of counts = sum of ell: 2000 cases (Riemann, 20000 points), failures {bad5}\n")
out.close()
print(open("misc_checks.log").read())
