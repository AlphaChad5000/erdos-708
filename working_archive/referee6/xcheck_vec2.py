# fault injection: remove window elements from the tables and check that vec.screen flags exactly the windows
# in which the (mutilated) graph on K is not matchable by greedy; compare with exact matching on the same graph.
import random, numpy as np
import vec, r6lib
rng = random.Random(5)
for M in (60, 150, 200):
    W, tabs, ks = vec.setup(M)
    keep = set(rng.sample(range(M), 2 * M // 3))    # delete a third of the window
    for d in tabs:
        t = tabs[d]
        for i in range(M):
            if i not in keep:
                t[:, i >> 6] &= np.uint64(~(1 << (i & 63)) & (2**64 - 1))
    xs = np.array([rng.randint(0, 10**9) for _ in range(4000)], dtype=np.int64)
    idx, kmax = vec.screen(M, xs)
    flagged = set(int(i) for i in idx)
    exact_bad = 0
    missed = 0
    for j in range(len(xs)):
        x = int(xs[j])
        nb = {}
        for k, facets in ks:
            m = 0
            for d in facets:
                row = tabs[d][x % d]
                for w in range(W):
                    m |= int(row[w]) << (64 * w)
            if m.bit_count() <= 23:
                nb[k] = m
        if any(v == 0 for v in nb.values()):
            bad = True
        else:
            match, owner = r6lib.max_matching(nb)
            bad = len(match) < len(nb)
        if bad:
            exact_bad += 1
            if j not in flagged:
                missed += 1
    print("M=%d: windows 4000, exactly-unmatchable %d, flagged by greedy %d, unmatchable but NOT flagged %d"
          % (M, exact_bad, len(flagged), missed))
    assert missed == 0
