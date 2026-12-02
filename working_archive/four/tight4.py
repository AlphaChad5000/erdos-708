"""tight4.py -- look for the regime where the four-factor certificate is tightest.
Random threshold structures (several weight families), p up to PMAX, L = p^e with e in [1, EMAX].
Reports the smallest CERT4/sources and CERT4 - sources, by range of e.
Usage: python tight4.py seed ntrials PMAX EMAX"""
import sys, random
from slack4 import analyse
from weak import primes_upto
rnd = random.Random(int(sys.argv[1])); NT = int(sys.argv[2]); PMAX = int(sys.argv[3]); EMAX = float(sys.argv[4]); D = 12
PR = [q for q in primes_upto(PMAX) if q >= 5]
bins = {}
for _ in range(NT):
    p = rnd.choice(PR); small = primes_upto(p - 1)
    e = rnd.uniform(1.0, EMAX); L = min(int(p ** e), 400000)
    kind = rnd.randrange(5)
    if kind == 0: a = rnd.randrange(1, D + 1); c = {r: a for r in small}
    elif kind == 1: c = {r: rnd.randrange(0, D + 1) for r in small}
    elif kind == 2:
        a = rnd.randrange(1, D); b = rnd.randrange(1, D); y = rnd.choice(small); c = {r: (a if r < y else b) for r in small}
    elif kind == 3: c = {r: max(1, D - int(D * i / len(small))) for i, r in enumerate(small)}
    else: c = {r: min(D, 1 + int(D * i / len(small))) for i, r in enumerate(small)}
    vals = sorted(set(c.values()))
    ts = set([rnd.randrange(D)])
    for v in vals:
        for v2 in vals:
            if 0 <= v + v2 - 1 < D: ts.add(v + v2 - 1)
        if 0 <= v - 1 < D: ts.add(v - 1)
    for t in sorted(ts):
        NS, loss, lossU, src = analyse(p, c, t, L)
        if src == 0: continue
        cert = NS + src - loss
        b = int(2 * e) / 2
        B = bins.setdefault(b, [0, None, None, 0])
        B[0] += 1
        if cert < src: B[3] += 1
        if B[1] is None or cert / src < B[1][0]: B[1] = (round(cert / src, 3), p, L, t, vals, cert, src)
        if B[2] is None or cert - src < B[2][0]: B[2] = (cert - src, p, L, t, vals, cert, src)
for b in sorted(bins):
    B = bins[b]
    print("e in [%.1f, %.1f): %4d cases, failures %d, smallest ratio %s, smallest difference %s" % (b, b + 0.5, B[0], B[3], B[1], B[2]), flush=True)
