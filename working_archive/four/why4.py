"""why4.py -- one explicit instance where the weight-ordered certificate fails, with the true count for comparison.
p = 43, all primes below 43 with weights rising slightly with the prime (0.60 + 0.001*index), theta = 0.99:
every pair of primes has weight > theta, no prime is heavy, so hosts = numbers with at least two prime factors
below 43 (the same up-set as for equal weights).  L = 410."""
import random
from gen4 import cert, sources
from weak import primes_upto
p = 43; L = 410; small = primes_upto(p - 1); th = 0.99
z = {r: 0.60 + 0.001 * i for i, r in enumerate(small)}
src = sources(p, z, th, L, small)
W = sorted(small, key=lambda r: (-z[r], r)); S = sorted(small)
print("sources:", src, " certificate, weight order:", cert(W, z, th, L), " certificate, size order:", cert(S, z, th, L))
def hosts(x):
    n = 0
    for c in range(x + 1, x + L + 1):
        m = c; om = 0
        for r in small:
            while m % r == 0: m //= r; om += 1
            if om >= 2: break
        n += om >= 2
    return n
rnd = random.Random(1); mn = min(hosts(rnd.randrange(10 ** 12)) for _ in range(3000))
print("fewest hosts in 3,000 random windows of length %d: %d" % (L, mn))
