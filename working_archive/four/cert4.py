"""cert4.py -- the four-factor case: a window-free certificate built from Theorem D.
Setting: prime p, weights c_r/D on the primes r < p, threshold t (0 <= t < D), length L.
  hosts   = elements c of a window of length L with w_{<p}(c) >= t+1
  sources = u <= L, u not p-smooth, at most two prime factors below p (with multiplicity), w_{<p}(u) >= t+1
Needed (H4): every window has at least as many hosts as there are sources.
Certificate: order the weighted primes by decreasing weight (ties: increasing size).  Count only hosts whose
heaviest prime h has weight >= t+1 (piece h: c = h*j, j free of the primes heavier than h), or whose two heaviest
primes r, r' (r heavier) have total weight >= t+1 (piece (r,r'): c = r r' j, j free of the primes heavier than r').
Theorem D bounds each piece below by max(0, z0 - |Q| - Lambda)(floor(L/n); Q).  CERT4 = sum of these bounds.
Usage: python cert4.py seed ntrials LMAX"""
import sys, random
from weak import Sieve, primes_upto
sys.setrecursionlimit(100000)
rnd = random.Random(int(sys.argv[1])); NT = int(sys.argv[2]); LMAX = int(sys.argv[3]); D = 12
def trial(p, c, t, L):
    small = [r for r in primes_upto(p - 1)]
    wtd = sorted((r for r in small if c[r] > 0), key=lambda r: (-c[r], r))
    pos = {r: i for i, r in enumerate(wtd)}
    sieves = {}
    def lower(l, k):                       # window of length l, primes wtd[:k]
        if l <= 0: return 0
        if k not in sieves: sieves[k] = Sieve(sorted(wtd[:k]))
        return sieves[k].lower(l, k)
    cert = 0
    for h in wtd:
        if c[h] >= t + 1: cert += lower(L // h, pos[h])
    light = [r for r in wtd if c[r] <= t]
    for i, r in enumerate(light):
        for r2 in light[i:]:
            if c[r] + c[r2] >= t + 1 and r * r2 <= L: cert += lower(L // (r * r2), pos[r2])
    src = 0
    for u in range(p, L + 1):
        m = u; w = 0; om = 0
        for r in small:
            while m % r == 0: m //= r; w += c[r]; om += 1
            if om > 2: break
        if m > 1 and om <= 2 and w >= t + 1: src += 1
    return cert, src
worst = None; fails = 0; n = 0
for _ in range(NT):
    p = rnd.choice([7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 53])
    kind = rnd.randrange(5)
    small = primes_upto(p - 1)
    if kind == 0: c = {r: rnd.randrange(0, D + 1) for r in small}
    elif kind == 1: c = {r: rnd.randrange(1, D // 2 + 2) for r in small}
    elif kind == 2: a = rnd.randrange(1, D + 1); c = {r: a for r in small}
    elif kind == 3: c = {r: rnd.choice([0, 3, 6, 6, 7, 12]) for r in small}
    else: c = {r: max(1, D - i) for i, r in enumerate(small)} if rnd.random() < .5 else {r: min(D, 1 + i) for i, r in enumerate(small)}
    L = rnd.randrange(p, LMAX)
    for t in sorted(set([0, D - 1] + [rnd.randrange(D) for _ in range(3)])):
        cert, src = trial(p, c, t, L)
        if src == 0: continue
        n += 1
        if cert < src:
            fails += 1
            if fails <= 6: print("  FAIL p=%d L=%d t=%d weights=%s  CERT4=%d < sources=%d" % (p, L, t, [c[r] for r in small], cert, src))
        if worst is None or cert - src < worst[0]: worst = (cert - src, p, L, t, [c[r] for r in small], cert, src)
print("%d cases with sources; certificate below the number of sources in %d; smallest CERT4 - sources: %s" % (n, fails, worst))
