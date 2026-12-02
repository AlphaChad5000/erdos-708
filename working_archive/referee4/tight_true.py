# Extra: true-graph matching for X = all 11-smooth <= L, |W| = L, at L where the smooth set is
# densest relative to L, with 300k random + structured windows each (single process).
import random, sys
from reflib import *
from exhaustive import kuhn
P = [2, 3, 5, 7, 11]
rng = random.Random(99)
tot = 0; bad = 0
for L in (64, 66, 70, 72, 75, 77, 80, 81, 84, 88, 90, 96, 98, 99, 100, 105, 108, 110, 112, 120, 121, 125, 126, 128):
    X = [k for k in smooth_numbers(P, L) if k not in P]
    X.sort(reverse=True)
    pf = {k: prime_factors(k) for k in X}
    N = 2**7 * 3**5 * 5**3 * 7**3 * 11**2
    for trial in range(4000):
        r = rng.random()
        if r < 0.3:
            x = rng.randrange(N)
        elif r < 0.7:
            x = N * rng.randrange(1, 50) - rng.randrange(1, L + 1)
        else:
            c = rng.choice(X); x = c * rng.randrange(1, 5000) - rng.randrange(1, c + 1)
        masks = []
        for k in X:
            m = 0
            for b in neighbours(k, x, L, pf[k]):
                m |= 1 << b
            masks.append(m)
        tot += 1
        if not kuhn(masks):
            bad += 1; print("FAIL", L, x)
print("true-graph matchings (bitmask Kuhn) L in 64..128:", tot, "failures:", bad)
