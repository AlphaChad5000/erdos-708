"""Self-tests of r5lib: masks vs definition, matching vs brute force, positive controls."""
import random, itertools
from r5lib import *

random.seed(12345)

# 1. masks agree with the definition of adjacency
nchk = 0
for M in list(range(4, 60)) + [97, 120, 200]:
    G = WindowGraph(M, cap=10**9)
    assert [k for k, _ in G.K] == [k for k in range(4, M + 1) if prime_factors(k) != [k]]
    for x in [0, 1, 2, random.randrange(10**6), random.randrange(10**12)]:
        ks, ms = G.candidates(x)
        for k, m in zip(ks, ms):
            for j in range(M):
                assert bool(m >> j & 1) == adjacent(k, x + 1 + j), (M, x, k, j)
                nchk += 1
print("adjacency entries cross-checked:", nchk)

# 2. cap filter: candidate iff |N(k)| <= cap (compare with unfiltered)
for M in range(20, 80):
    G = WindowGraph(M, cap=17)
    G0 = WindowGraph(M, cap=10**9)
    for _ in range(40):
        x = random.randrange(10**9)
        ks, ms = G.candidates(x)
        ks0, ms0 = G0.candidates(x)
        want = [(k, m) for k, m in zip(ks0, ms0) if m.bit_count() <= 17]
        assert list(zip(ks, ms)) == want
print("cap filter OK")

# 3. matching vs brute-force Hall check on random small bipartite graphs
def brute_matchable(masks):
    n = len(masks)
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            m = 0
            for i in S:
                m |= masks[i]
            if m.bit_count() < r:
                return False
    return True

nt = 0; nbad = 0
for _ in range(20000):
    n = random.randint(1, 8); R = random.randint(1, 9)
    masks = [random.getrandbits(R) & random.getrandbits(R) if random.random() < .5 else random.getrandbits(R) for _ in range(n)]
    size, viol = max_matching(masks)
    bm = brute_matchable(masks)
    assert (viol is None) == bm
    if viol is not None:
        nbad += 1
        assert len(set(viol)) == len(viol)
        assert union_mask(masks, viol).bit_count() == len(viol) - 1
        ms_, sub = min_violator_size(masks, limit=18)
        # brute minimum violator
        best = None
        for r in range(1, n + 1):
            for S in itertools.combinations(range(n), r):
                if union_mask(masks, S).bit_count() < r:
                    best = r; break
            if best: break
        assert ms_ == best, (masks, ms_, best)
    else:
        assert size == n
    nt += 1
print("matching tests:", nt, "of which non-matchable:", nbad)

# 4. positive control: shorten the window (L < M); violators must then be found.
found = 0
for M in range(20, 60):
    for L in (M // 2, M - 5, M - 2):
        G = WindowGraph(M, cap=17, L=L)
        for x in range(0, 3000):
            r = check_window(G, x)
            if r:
                found += 1
                X = r["violator"]
                # verify from the definition
                N = {b for b in range(x + 1, x + L + 1) if any(adjacent(k, b) for k in X)}
                assert len(N) < len(X)
print("positive control (window shorter than M): violators found and verified:", found)
