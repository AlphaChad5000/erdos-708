import random
from reflib import hopcroft_karp, hall_certificate
from exhaustive import kuhn, hall_violator
random.seed(7)
n_ok = 0; n_def = 0
for trial in range(30000):
    n = random.randint(1, 9); w = random.randint(1, 10)
    pr = random.choice([0.1, 0.2, 0.35, 0.5])
    adj = [[j for j in range(w) if random.random() < pr] for i in range(n)]
    masks = [sum(1 << j for j in a) for a in adj]
    mL, mR = hopcroft_karp(adj, w)
    size = sum(1 for v in mL if v >= 0)
    # brute-force max matching size via deficiency version of Hall: max over S of |S|-|N(S)|
    best = 0
    for S in range(1, 1 << n):
        u = 0; c = 0
        for i in range(n):
            if S >> i & 1:
                u |= masks[i]; c += 1
        best = max(best, c - bin(u).count("1"))
    assert size == n - best, (adj, size, best)
    assert (size == n) == kuhn(masks)
    if size < n:
        hall_certificate(adj, mL, mR); n_def += 1
    n_ok += 1
print("Hopcroft-Karp max matching size == n - max deficiency (brute force) on", n_ok, "random graphs;", n_def, "deficient")
