"""Shared helpers for the referee-18 checks (written independently by the referee)."""
import math
import numpy as np


def primes_below(p):
    return [q for q in range(2, p) if all(q % r for r in range(2, int(q ** 0.5) + 1))]


def prod(xs):
    r = 1
    for x in xs:
        r *= x
    return r


def smooth_part(n, primes):
    """p-smooth part of n, where primes = list of primes below p."""
    m = 1
    for q in primes:
        while n % q == 0:
            n //= q
            m *= q
    return m


def free_indicator(S, N, start=0):
    """bool array f[i] = (start+i) has no prime factor in S, for i in [0,N). 0 counts as not free if S nonempty."""
    idx = np.arange(start, start + N, dtype=np.int64)
    f = np.ones(N, dtype=bool)
    for q in S:
        f &= (idx % q != 0)
    return f


def smooth_over_indicator(T, N):
    """ind[t] for t in [0,N): t>=1 and every prime factor of t lies in T (1 counted)."""
    r = np.arange(N, dtype=np.int64)
    r[0] = 0
    for q in T:
        while True:
            msk = (r > 0) & (r % q == 0)
            if not msk.any():
                break
            r[msk] //= q
    return r == 1


def not_p_smooth_indicator(p, N):
    """ind[t] for t in [0,N): t>=1 and t has a prime factor >= p."""
    r = np.arange(N, dtype=np.int64)
    for q in primes_below(p):
        while True:
            msk = (r > 0) & (r % q == 0)
            if not msk.any():
                break
            r[msk] //= q
    return r > 1


def lcm_list(xs):
    r = 1
    for x in xs:
        r = r * x // math.gcd(r, x)
    return r
