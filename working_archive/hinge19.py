"""Statement (M): the matching that would give the hinge inequality for all weights.

For a prime p, a length L and a window J = {x+1, ..., x+L}, the sources are the
u <= L that have a prime factor >= p. Write m(u) for the part of u made of the
primes below p. (M) says the sources can be sent injectively into J so that
m(u) divides the image of u.

Sources with the same m are interchangeable, so this is a transport problem:
demand c_m at each m, and a host b can serve m when m divides b. The script
finds a maximum assignment by augmenting paths and reports any deficiency.

  python hinge19.py exh LMAX          every window position, every prime p, L <= LMAX
  python hinge19.py rand LMAX N SEED  N random and structured windows per (L, p)
"""
from __future__ import annotations

import random
import sys
from math import gcd


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(n + 1) if s[i]]


def smooth_part(u, small):
    m = 1
    for q in small:
        while u % q == 0:
            u //= q
            m *= q
    return m, u


def demands(L, p, small):
    """c[m] = number of u <= L with a prime factor >= p and smooth part m."""
    c = {}
    for u in range(2, L + 1):
        m, rest = smooth_part(u, small)
        if rest > 1:
            c[m] = c.get(m, 0) + 1
    return c


def deficiency(L, x, ms, cs):
    """Maximum assignment of the demands to hosts x+1..x+L. Returns the shortfall."""
    # Largest m first: they have the fewest hosts.
    hosts_of = []
    for m in ms:
        first = (x // m + 1) * m
        hosts_of.append(range(first - x - 1, L, m))
    owner = [-1] * L
    short = 0

    def augment(i, seen):
        for h in hosts_of[i]:
            if not seen[h]:
                seen[h] = 1
                o = owner[h]
                if o < 0 or augment(o, seen):
                    owner[h] = i
                    return True
        return False

    for i, c in enumerate(cs):
        for _ in range(c):
            # Cheap try first: a free host.
            done = False
            for h in hosts_of[i]:
                if owner[h] < 0:
                    owner[h] = i
                    done = True
                    break
            if not done:
                seen = bytearray(L)
                if not augment(i, seen):
                    short += 1
    return short


def lcm_list(v):
    l = 1
    for a in v:
        l = l * a // gcd(l, a)
    return l


def instance(L, p, allp):
    small = [q for q in allp if q < p]
    c = demands(L, p, small)
    ms = sorted(c, reverse=True)
    cs = [c[m] for m in ms]
    return ms, cs


def run_exh(LMAX):
    allp = primes_upto(LMAX)
    total = 0
    worst = 0
    for L in range(2, LMAX + 1):
        for p in allp:
            if p > L or p == 2:
                continue
            ms, cs = instance(L, p, allp)
            if not ms or ms == [1]:
                continue
            period = lcm_list(ms)
            for x in range(period):
                d = deficiency(L, x, ms, cs)
                total += 1
                if d:
                    worst = max(worst, d)
                    print("FAIL L=%d p=%d x=%d short=%d" % (L, p, x, d), flush=True)
        if L % 10 == 0:
            print("L=%d done, windows so far %d, failures worst %d" % (L, total, worst), flush=True)
    print("exhaustive L<=%d: %d windows, worst shortfall %d" % (LMAX, total, worst))


def structured_x(L, ms, rng):
    """Window starts meant to be hostile: around common multiples, and residues
    chosen prime power by prime power."""
    period = lcm_list(ms)
    kind = rng.randrange(4)
    if kind == 0:
        return rng.randrange(period)
    if kind == 1:
        return (period * rng.randrange(1, 50) - rng.randrange(1, L + 1)) % (period * 50)
    if kind == 2:
        return period * rng.randrange(1, 50)
    return (period - rng.randrange(1, L + 1) // 2) % period


def run_rand(LMAX, N, seed):
    rng = random.Random(seed)
    allp = primes_upto(LMAX)
    total = 0
    worst = 0
    for _ in range(N):
        L = rng.randrange(30, LMAX + 1)
        cand = [q for q in allp if 3 <= q <= L // 2]
        p = rng.choice(cand)
        ms, cs = instance(L, p, allp)
        if not ms or ms == [1]:
            continue
        x = structured_x(L, ms, rng)
        d = deficiency(L, x, ms, cs)
        total += 1
        if d:
            worst = max(worst, d)
            print("FAIL L=%d p=%d x=%d short=%d" % (L, p, x, d), flush=True)
    print("sampled L<=%d: %d windows, worst shortfall %d" % (LMAX, total, worst))


if __name__ == "__main__":
    sys.setrecursionlimit(100000)
    mode = sys.argv[1]
    if mode == "exh":
        run_exh(int(sys.argv[2]))
    else:
        run_rand(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
