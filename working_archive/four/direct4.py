"""direct4.py -- (H4) checked directly on every window, and the certificate checked against the true minimum.
p in {7, 11, 13}; random weights c_r/12 on the primes r < p; threshold t.
hosts(c) :  w_{<p}(c) >= t+1  (weights with multiplicity).  The property is periodic with period prod r^k,
            k = smallest exponent with k*c_r >= t+1 (or 1), so all window positions are covered by one period.
For every L <= LMAX:  minimum over all windows of length L of the number of hosts  >=  CERT4  >=  sources ?
Usage: python direct4.py seed ntrials LMAX"""
import sys, random
import numpy as np
from slack4 import analyse
from weak import primes_upto
rnd = random.Random(int(sys.argv[1])); NT = int(sys.argv[2]); LMAX = int(sys.argv[3]); D = 12
ncase = 0; bad_h4 = 0; bad_cert = 0; tight = None
for _ in range(NT):
    p = rnd.choice([7, 7, 11, 11, 13]); small = primes_upto(p - 1)
    kind = rnd.randrange(3)
    if kind == 0: c = {r: rnd.randrange(0, D + 1) for r in small}
    elif kind == 1: a = rnd.randrange(3, D + 1); c = {r: a for r in small}
    else: c = {r: rnd.choice([4, 5, 6, 7, 8, 12]) for r in small}
    t = rnd.randrange(D)
    per = 1
    for r in small:
        if c[r] > 0:
            k = 1
            while k * c[r] < t + 1 and k < 4: k += 1
            per *= r ** k
    if per > 6_000_000: continue
    n = per + LMAX + 1
    w = np.zeros(n + 1, dtype=np.int32)
    for r in small:
        if c[r] == 0: continue
        pw = r
        while pw <= n:
            w[pw::pw] += c[r]; pw *= r
    host = (w >= t + 1).astype(np.int64); host[0] = 0
    cs = np.concatenate(([0], np.cumsum(host[1:])))          # cs[i] = hosts among 1..i
    for L in sorted(set([rnd.randrange(p, LMAX) for _ in range(6)])):
        NS, loss, lossU, src = analyse(p, c, t, L)
        if src == 0: continue
        cert = NS + src - loss
        mn = int((cs[L:L + per] - cs[0:per]).min())           # windows {x+1..x+L}, x = 0..per-1
        ncase += 1
        if mn < src: bad_h4 += 1; print("H4 FAILS", p, c, t, L, mn, src)
        if mn < cert: bad_cert += 1; print("CERT ABOVE TRUE MINIMUM", p, c, t, L, mn, cert)
        if tight is None or mn - src < tight[0]: tight = (mn - src, p, L, t, sorted(c.items()), mn, cert, src)
print("%d cases (all window positions): (H4) fails in %d; certificate above the true minimum in %d" % (ncase, bad_h4, bad_cert))
print("smallest (true minimum of hosts - sources): (diff, p, L, t, weights, min hosts, CERT4, sources) =", tight)
