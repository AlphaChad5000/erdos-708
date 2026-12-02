"""cert4b.py -- the certificate of cert4.py for three orders of the weighted primes:
   W  : decreasing weight (ties by size)     S+ : increasing size      S- : decreasing size
For an order, a host is counted if the minimal prefix (in that order) of its weighted prime factors whose weight
reaches t+1 has length 1 or 2; its piece is  core * j  with j free of the weighted primes that come before the last
prime of the core.  Each piece is bounded below by Theorem D.  Prints the smallest (certificate - sources) and the
smallest ratio certificate/sources for each order.   Usage: python cert4b.py seed ntrials LMAX PMAX"""
import sys, random
from weak import Sieve, primes_upto
sys.setrecursionlimit(100000)
rnd = random.Random(int(sys.argv[1])); NT = int(sys.argv[2]); LMAX = int(sys.argv[3]); PMAX = int(sys.argv[4]); D = 12
def cert(order, c, t, L):
    pos = {r: i for i, r in enumerate(order)}
    sieves = {}
    def lower(l, k):
        if l <= 0: return 0
        if k not in sieves: sieves[k] = Sieve(sorted(order[:k]))
        return sieves[k].lower(l, k)
    tot = 0
    for i, r in enumerate(order):
        if c[r] >= t + 1:
            tot += lower(L // r, i)                         # core r : nothing earlier in the order divides the host
        else:
            for k in range(i, len(order)):                  # core r * r2, r first in the order, r2 = order[k]
                r2 = order[k]
                if c[r] + c[r2] >= t + 1 and r * r2 <= L: tot += lower(L // (r * r2), k)
    return tot
def sources(p, c, t, L, small):
    src = 0
    for u in range(p, L + 1):
        m = u; w = 0; om = 0
        for r in small:
            while m % r == 0: m //= r; w += c[r]; om += 1
            if om > 2: break
        if m > 1 and om <= 2 and w >= t + 1: src += 1
    return src
PR = [q for q in primes_upto(PMAX) if q >= 7]
res = {"W": [None, None, 0], "S+": [None, None, 0], "S-": [None, None, 0]}; n = 0
for _ in range(NT):
    p = rnd.choice(PR); small = primes_upto(p - 1)
    kind = rnd.randrange(6)
    if kind == 0: c = {r: rnd.randrange(0, D + 1) for r in small}
    elif kind == 1: c = {r: rnd.randrange(1, D // 2 + 2) for r in small}
    elif kind == 2: a = rnd.randrange(1, D + 1); c = {r: a for r in small}
    elif kind == 3: c = {r: rnd.choice([0, 3, 6, 6, 7, 12]) for r in small}
    elif kind == 4: c = {r: max(1, D - i) for i, r in enumerate(small)}
    else: c = {r: min(D, 1 + i) for i, r in enumerate(small)}
    L = rnd.randrange(p, LMAX)
    wtd = [r for r in small if c[r] > 0]
    orders = {"W": sorted(wtd, key=lambda r: (-c[r], r)), "S+": sorted(wtd), "S-": sorted(wtd, reverse=True)}
    for t in sorted(set([0, D - 1, D // 2] + [rnd.randrange(D) for _ in range(2)])):
        src = sources(p, c, t, L, small)
        if src == 0: continue
        n += 1
        for name, od in orders.items():
            ce = cert(od, c, t, L)
            R = res[name]
            if R[0] is None or ce - src < R[0][0]: R[0] = (ce - src, p, L, t, ce, src)
            if R[1] is None or ce / src < R[1][0]: R[1] = (round(ce / src, 3), p, L, t, ce, src)
            if ce < src: R[2] += 1
print("%d cases with sources (L < %d, p <= %d)" % (n, LMAX, PMAX))
for name in res:
    print("  order %-2s: failures %d ; smallest difference %s ; smallest ratio %s" % (name, res[name][2], res[name][0], res[name][1]))
