"""Further exact tests of the hybrid construction on mixed adversarial instances:
A = (pair/triple products of a block of primes) + (smooth numbers) + (primes and
prime multiples), window centred on a common multiple, with a forced small Y so
that both branches (LP part S and two-element part T) are exercised together.
For each instance and several values of Y the cover is verified exactly and the
accounting |B| <= |B_S| + 2|T| is asserted; when Y >= |B_S| + 2|T| we also assert
that no enlargement of Y was needed (the freshness count of Step 2)."""
import random, math, itertools, sys
from lib708 import *

def mixed(rng, P_lo, ell, extra):
    ps = [p for p in primes_upto(6 * P_lo) if p >= P_lo][:ell]
    A = set(math.prod(c) for c in itertools.combinations(ps, 2))
    A |= set(math.prod(c) for c in itertools.combinations(ps[: min(ell, 5)], 3))
    M = max(A)
    small = [a for a in range(2, M + 1)]
    A |= set(rng.sample(small, extra))
    big = [p for p in primes_upto(M) if p > M // 4]
    A |= set(rng.sample(big, min(len(big), extra // 2)))
    A |= set(2 * p for p in rng.sample(big, min(len(big), extra // 3)) if 2 * p <= M)
    A = sorted(A)
    M = A[-1]
    x = centred_shift(M, ps, M // 2, rng)
    return A, x

rng = random.Random(2026)
tot = 0
both = 0
for P_lo, ell, extra in [(11, 4, 10), (17, 5, 20), (23, 6, 30), (31, 7, 40), (41, 8, 60)]:
    for rep in range(6):
        A, x = mixed(rng, P_lo, ell, extra)
        n = len(A)
        for Y in sorted(set([2, 5, n // 2 + 1, n, 2 * n, 4 * n])):
            res = hybrid_cover(A, x, Y=Y)
            assert res["B"] <= res["BS"] + 2 * res["t"]
            if Y >= res["BS"] + 2 * res["t"]:
                assert res["Y"] == Y, "freshness failed although Y >= |B_S| + 2t"
            tot += 1
            if res["s"] and res["t"]:
                both += 1
    print(f"P>={P_lo} ell={ell}: ok (n about {n}, M={A[-1]})"); sys.stdout.flush()
print("instances:", tot, " with both parts nonempty:", both)
