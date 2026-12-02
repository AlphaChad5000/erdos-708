"""Fractional split assignment on sparse adversarial instances: Erdos-Suranyi
families (pair and triple products, centred window) and divisor-rich sets in
windows with a highly divisible centre."""
import sys, random, time
from split_assign import *
from test_hybrid import es_instance, gen_centre
rng = random.Random(99)
tot = bad = 0
for P, ell, r in [(17, 3, 2), (29, 4, 2), (53, 5, 2), (101, 7, 2), (11, 4, 3), (13, 5, 3), (17, 5, 3), (23, 6, 3)]:
    for rep in range(3):
        A, x = es_instance(P, ell, r, rng)
        if max(A) > 30000: continue
        t0 = time.time()
        ok = fractional_feasible(A, x)
        tot += 1; bad += (not ok)
        print(f"ES P>={P} ell={ell} r={r} n={len(A)} M={max(A)} feasible={ok} ({time.time()-t0:.1f}s)"); sys.stdout.flush()
g = gen_centre(1500, 40)
for rep in range(40):
    A, x = g(rng)
    ok = fractional_feasible(A, x)
    tot += 1; bad += (not ok)
print("centre-type instances done")
print("total", tot, "infeasible", bad)
