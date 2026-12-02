# check the "In words" description of the construction:
# mu(k) is a multiple of k/P+(k); v_q(mu(k)) = v_q(k) for primes q below the second-largest
# prime factor of k (with multiplicity).
import random
from reflib import *
P = [2, 3, 5, 7, 11]
def vq(n, q):
    e = 0
    while n % q == 0:
        n //= q; e += 1
    return e
rng = random.Random(3)
n = 0; bad_mult = 0; bad_val = 0; bad_val_distinct = 0
for trial in range(400):
    M = rng.randrange(12, 30000)
    X = smooth_numbers(P, M)
    x = rng.choice([0, rng.randrange(10**9), 2**20 * 3**12 * 5**8 * 7**6 * 11**5 - rng.randrange(1, M + 1)])
    mu = construct(P, 0, X, x + 1, x + M)
    for k in X:
        fac = []
        kk = k
        for q in P:
            while kk % q == 0:
                fac.append(q); kk //= q
        n += 1
        b = mu[k]
        if b % (k // fac[-1]) != 0:
            bad_mult += 1
        if len(fac) >= 2:
            second = fac[-2]
            if any(vq(b, q) != vq(k, q) for q in P if q < second):
                bad_val += 1
print("elements checked", n, "not multiple of k/P+(k):", bad_mult, "valuation pattern violated:", bad_val)
