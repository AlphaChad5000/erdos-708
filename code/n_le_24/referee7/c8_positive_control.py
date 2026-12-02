# Positive control for the engine: random bipartite graphs, pipeline (matching deficiency, then
# exact search for a violator with |N(X)| <= limit) versus brute force over all subsets.
import random
from engine import matching_deficiency, find_small_violator

rnd = random.Random(12345)
tot = 0; pos = 0; mism = 0; defmis = 0
for trial in range(60000):
    n = rnd.randint(1, 11)
    nr = rnd.randint(1, 12)
    limit = rnd.randint(1, 8)
    dens = rnd.choice([0.1, 0.2, 0.35])
    nb = []
    for i in range(n):
        m = 0
        for b in range(nr):
            if rnd.random() < dens:
                m |= 1 << b
        if m == 0:
            m = 1 << rnd.randrange(nr)
        nb.append(m)
    # brute force
    un = [0] * (1 << n)
    bf = False
    maxdef = 0
    for s in range(1, 1 << n):
        low = s & -s
        un[s] = un[s ^ low] | nb[low.bit_length() - 1]
        d = s.bit_count() - un[s].bit_count()
        if d > maxdef:
            maxdef = d
        if d > 0 and un[s].bit_count() <= limit:
            bf = True
    # pipeline as used in check_window (elements with |N(k)| > limit are dropped first)
    nb2 = [m for m in nb if m.bit_count() <= limit]
    eng = False
    if nb2 and matching_deficiency(nb2) > 0:
        H, concl = find_small_violator(nb2, limit)
        assert concl
        eng = H is not None
    if matching_deficiency(nb) != maxdef:
        defmis += 1
    tot += 1
    pos += bf
    if bf != eng:
        mism += 1
print("positive control: %d random graphs, %d with a small violator (brute force), pipeline mismatches: %d, deficiency mismatches (Koenig/Hall): %d" % (tot, pos, mism, defmis))
