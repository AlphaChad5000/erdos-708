# Direct test of Theorem S as stated: sets A with |A| <= 14, window of length M = max A,
# true graph, own matching (Hopcroft-Karp from reflib).  Structured + random A.
import random, time
from reflib import *
rng = random.Random(2024)
sm13 = smooth_numbers([2, 3, 5, 7, 11, 13], 10**9)
sm11 = [k for k in sm13 if k % 13]
t0 = time.time(); n = 0; bad = 0; fam = {}
while time.time() - t0 < 150:
    f = rng.choice(["delta", "smoothtop", "random", "mixed", "lowest"])
    if f == "delta":
        delta = rng.choice([1, 2, 3, 4, 6, 12, 13, 26, 60, 169, 2310, rng.choice(sm13[:3000])])
        ms = rng.sample(range(2, 17), rng.randrange(2, 15))
        A = sorted(delta * m for m in ms)
    elif f == "smoothtop":
        M = rng.choice(sm13[20:20000])
        pool = [k for k in sm13 if M // 14 < k <= M]
        A = sorted(set(rng.sample(pool, min(len(pool), rng.randrange(1, 15))) + [M]))[-14:]
    elif f == "random":
        M = rng.randrange(4, 400)
        A = sorted(set(rng.sample(range(2, M + 1), min(M - 1, rng.randrange(1, 15))) + [M]))[-14:]
    elif f == "mixed":
        M = rng.choice(sm13[20:5000]) + rng.randrange(0, 3)
        pool = [k for k in range(max(2, M - 40), M + 1)] + [k for k in sm13 if M // 14 < k <= M]
        A = sorted(set(rng.sample(pool, min(len(pool), rng.randrange(1, 15))) + [M]))[-14:]
    else:
        M = rng.choice(sm11[20:4000])
        A = None
    M = max(A) if A else M
    N = 1
    for p in (2, 3, 5, 7, 11, 13):
        e = 0
        while p ** (e + 1) <= M:
            e += 1
        N *= p ** (e + rng.randrange(0, 2))
    x = rng.choice([0, rng.randrange(10**12), N * rng.randrange(1, 100) - rng.randrange(1, M + 1),
                    N - 1, N - M, rng.randrange(0, 3 * M)])
    if A is None:
        # the 14 elements of [2..M] (13-smooth, > M/14) with the fewest neighbours in this window
        cand = [k for k in sm13 if M // 14 < k <= M]
        cand.sort(key=lambda k: len(neighbours(k, x, M)))
        A = sorted(cand[:14])
    assert len(A) <= 14 and max(A) <= M and min(A) >= 2
    ids = {}; adj = []
    for k in A:
        a = []
        for b in sorted(neighbours(k, x, M)):
            if b not in ids:
                ids[b] = len(ids)
            a.append(ids[b])
        adj.append(a)
    mL, mR = hopcroft_karp(adj, len(ids))
    n += 1; fam[f] = fam.get(f, 0) + 1
    if any(v < 0 for v in mL):
        bad += 1; print("VIOLATION", A, x, M)
print("Theorem S direct: sets tested", n, fam, "without saturating matching:", bad)
