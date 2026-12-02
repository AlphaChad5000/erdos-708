# Referee 6: self-tests of r6lib (neighbourhoods vs gcd definition; small_violator vs brute force)
import random, itertools, time
from r6lib import *

rng = random.Random(7)
t0 = time.time()
# 1. neighbourhood masks agree with the gcd definition
n = 0
for _ in range(1500):
    M = rng.randint(2, 140)
    x = rng.choice([0, rng.randint(0, 300), rng.randint(0, 10 ** 9)])
    a = neighbourhoods(M, x, 23)
    b = brute_check_window(M, x, 23)
    assert a == b, (M, x)
    n += 1
print("neighbourhoods == gcd-definition on", n, "windows")

# 2. small_violator vs brute force over all subsets, random small bipartite graphs with cap
def brute(nb, cap):
    ks = list(nb)
    for r in range(1, len(ks) + 1):
        for S in itertools.combinations(ks, r):
            H = 0
            for k in S:
                H |= nb[k]
            if H.bit_count() < r and H.bit_count() <= cap:
                return True
    return False
agree = 0
pos = 0
for _ in range(6000):
    nk = rng.randint(1, 9)
    nbits = rng.randint(1, 9)
    cap = rng.choice([2, 3, 4, 23])
    nb = {}
    for k in range(nk):
        m = 0
        for b in range(nbits):
            if rng.random() < rng.choice([0.15, 0.3, 0.5]):
                m |= 1 << b
        if m == 0:
            m = 1 << rng.randrange(nbits)
        if m.bit_count() <= cap:
            nb[k] = m
    if not nb:
        continue
    v = small_violator(nb, cap)
    bf = brute(nb, cap)
    assert (v is not None) == bf, (nb, cap, v, bf)
    if v is not None:
        H = 0
        for k in v:
            H |= nb[k]
        assert H.bit_count() < len(v) and H.bit_count() <= cap
        pos += 1
    agree += 1
print("small_violator agrees with subset brute force on", agree, "random graphs (", pos, "with violators )")

# 3. a planted violator in the real graph is detected when the cap/size is relaxed artificially:
#    truncated window (shorter than max A) -- e.g. A = {4, 6, 9} in a window of length 2 ... use generic graphs:
#    here: integers k in [2, M] but window of length M' < M can violate Hall; check that the code sees it.
def nb_trunc(M, x, Mwin):
    nb = {}
    for k in range(2, M + 1):
        m = 0
        for i in range(Mwin):
            if adjacent(k, x + 1 + i):
                m |= 1 << i
        nb[k] = m
    return nb
found = 0
for _ in range(300):
    M = rng.randint(6, 30)
    x = rng.randint(0, 1000)
    nb = nb_trunc(M, x, M // 2)
    nb = {k: m for k, m in nb.items() if m}
    v = small_violator(nb, 10 ** 9)
    assert v is not None      # more left vertices than right vertices
    found += 1
print("planted (truncated-window) violators detected:", found)
print("time", round(time.time() - t0, 1))
