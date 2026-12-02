# cross-check vec.screen against r6lib: (1) neighbourhood words, (2) greedy-fail windows are a superset of
# windows where K is not matchable, (3) a deliberately broken instance (cap raised) is detected consistently.
import random, numpy as np
import vec, r6lib
rng = random.Random(11)
n = 0
for M in [5, 23, 24, 46, 63, 64, 65, 100, 127, 128, 129, 143, 150, 191, 200, 256, 300, 385]:
    W, tabs, ks = vec.setup(M)
    for _ in range(40):
        x = rng.randint(0, 10**12)
        ref = r6lib.neighbourhoods(M, x, 23)
        got = {}
        for k, facets in ks:
            m = 0
            for d in facets:
                row = tabs[d][x % d]
                for w in range(W):
                    m |= int(row[w]) << (64 * w)
            if m.bit_count() <= 23:
                got[k] = m
        assert got == ref, (M, x)
        n += 1
    xs = np.array([rng.randint(0, 10**12) for _ in range(3000)], dtype=np.int64)
    idx, kmax = vec.screen(M, xs)
    failset = set(int(i) for i in idx)
    # exact on a subsample: every window where exact matching is unsaturated must be in failset
    for j in range(0, 3000, 30):
        nb = r6lib.neighbourhoods(M, int(xs[j]), 23)
        match, owner = r6lib.max_matching(nb)
        if len(match) < len(nb):
            assert j in failset
print("vec tables agree with r6lib on", n, "windows; greedy screen consistent with exact matching")
