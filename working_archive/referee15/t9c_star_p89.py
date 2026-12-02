# Referee 15, test 9c: the one instance of t9b in which (star) fails although the order is
# "heavy first, then increasing prime".  Regenerates the instance (same seed as t9b), prints it, and
# evaluates (star) for every L <= 40000 (i) with that relaxed order and (ii) with the order the paper
# prescribes (decreasing weight; the weights are distinct, so that order is forced).
import random, sys
import numpy as np
from common import primes_upto, z0, Lam
import t5_F2 as T5
import t9b_star_relaxed as R
import t9_star as S

rng = random.Random(9092)
U = 1000
plist = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 127, 151, 199]
found = None
for p in plist:
    nb = len(primes_upto(p - 1))
    cand = []
    for rep in range(14):
        zl = rng.sample(range(1, U + 1), nb)
        th = rng.choice([100, 200, 300, 400, 500, 600, 700, 800, 950])
        cand.append((tuple(zl), th))
    for rep in range(6):
        zl = [rng.choice([0, 300, 400, 500, 600, 1000]) for _ in range(nb)]
        th = rng.choice([300, 500, 600, 900])
    if p == 89:
        for zl, th in cand:
            r = R.profile((p, zl, th, 40000, "E"))
            if r[2]:
                found = (zl, th, r)
zl, th, r = found
below = primes_upto(88)
print("instance: p=89, theta=%d/1000, weights*1000 by prime:" % th, dict(zip(below, zl)))
print("heavy primes:", [q for q, z in zip(below, zl) if z > th])
print("relaxed order (heavy first, increasing prime):  failing L:", r[2], " first:", r[3], " (min slack, at L):", r[4], " min rhs/lhs:", r[5])
r2 = S.profile((89, zl, th, 0, 40000, 1, "forced"))
print("paper's order (decreasing weight, forced):       failing L:", r2[4], " first:", r2[5], " (min slack, at L):", r2[6])
# literal re-computation at one failing L with the memoised recursion (independent of the tables)
L = r[3]
z = dict(zip(below, zl))
order, cores = R.cores_relaxed(below, z, th)
lhs = 0
for n, Q, e in cores:
    l = L // n
    if l:
        lhs += min(z0(l, Q), len(Q) + Lam(l, Q))
ar = T5.Arith(89, L)
w = np.zeros(L + 1, dtype=np.int64)
for q in below:
    w += z[q] * ar.V[q]
inU = np.zeros(L + 1, dtype=bool)
for n, Q, e in cores:
    for k in range(n, L + 1, n):
        j = k // n
        if all(j % s for s in Q):
            assert not inU[k]
            inU[k] = True
rhs = int((inU & (~ar.rough_part_gt1 | (ar.om >= 3))).sum())
src = int((ar.rough_part_gt1 & (ar.om <= 2) & (w > th)).sum())
print("literal check at L=%d (relaxed order): lhs=%d rhs=%d  -> %s ; N=%d, sources=%d, F2 bound N-lhs=%d"
      % (L, lhs, rhs, "(star) FAILS" if lhs > rhs else "ok", int(inU.sum()), src, int(inU.sum()) - lhs))
