# cross-check: vectorised neighbourhood tables of exhaustive.py against r6lib (gcd-validated)
import random, numpy as np
import exhaustive, r6lib
rng = random.Random(3)
n = 0
for M in range(2, 50):
    tabs, ks = exhaustive.setup(M)
    for _ in range(60):
        x = rng.randint(0, 10**7)
        ref = r6lib.neighbourhoods(M, x, 23)
        got = {}
        for k, facets in ks:
            m = 0
            for d in facets:
                m |= int(tabs[d][x % d])
            if m.bit_count() <= 23:
                got[k] = m
        assert got == ref, (M, x)
        n += 1
print("vectorised tables agree with r6lib on", n, "windows, M=2..49")
