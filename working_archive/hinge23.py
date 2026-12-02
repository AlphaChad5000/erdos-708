"""Does a simple greedy rule always produce the matching of Statement (M)?

Classes are the p-smooth parts m, taken from the largest to the smallest. Class m
needs c_m = (number of p-rough t with 1 < t <= L/m) hosts that are multiples of m.
It takes free multiples of m in the order given by a rule on the host's own
p-smooth part s(b):
  small   smallest s(b) first (hosts with exactly the part m come first)
  large   largest s(b) first
  ratio   smallest number of prime factors of s(b)/m first, then smallest s(b)
A rule that never fails would be an explicit construction, and a candidate for
a proof by an exchange argument.

  python hinge23.py exh LMAX
  python hinge23.py rand LMAX N SEED
"""
from __future__ import annotations

import random
import sys
from math import gcd

RULES = ["small", "large", "ratio"]


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(n + 1) if s[i]]


def split(u, small):
    m = 1
    om = 0
    for q in small:
        while u % q == 0:
            u //= q
            m *= q
            om += 1
    return m, u, om


def demands(L, small):
    c = {}
    for u in range(2, L + 1):
        m, rest, _ = split(u, small)
        if rest > 1:
            c[m] = c.get(m, 0) + 1
    return sorted(c.items(), reverse=True)


def greedy(L, x, small, dem, rule):
    parts = []
    for b in range(x + 1, x + L + 1):
        m, _, om = split(b, small)
        parts.append((m, om))
    free = [True] * L
    for m, c in dem:
        first = (x // m + 1) * m - x - 1
        cand = [i for i in range(first, L, m) if free[i]]
        if len(cand) < c:
            return m
        if rule == "small":
            cand.sort(key=lambda i: parts[i][0])
        elif rule == "large":
            cand.sort(key=lambda i: -parts[i][0])
        else:
            cand.sort(key=lambda i: (parts[i][1], parts[i][0]))
        for i in cand[:c]:
            free[i] = False
    return 0


def lcm_list(v):
    l = 1
    for a in v:
        l = l * a // gcd(l, a)
    return l


def run_exh(LMAX):
    allp = primes_upto(LMAX)
    fails = {r: 0 for r in RULES}
    first = {r: None for r in RULES}
    tot = 0
    for L in range(5, LMAX + 1):
        for p in allp:
            if p > L or p < 5:
                continue
            small = [q for q in allp if q < p]
            dem = demands(L, small)
            if not dem:
                continue
            # the host's own smooth part matters, so use the full period
            period = 1
            for q in small:
                qa = q
                while qa <= L:
                    qa *= q
                period *= qa
            if period > 300000:
                continue
            for x in range(period):
                tot += 1
                for r in RULES:
                    if fails[r] > 50:
                        continue
                    bad = greedy(L, x, small, dem, r)
                    if bad:
                        fails[r] += 1
                        if first[r] is None:
                            first[r] = (L, p, x, bad)
        if L % 5 == 0:
            print("L=%d: windows %d, failures %s" % (L, tot, fails), flush=True)
    print("exhaustive L<=%d: windows %d, failures %s (counting stops at 51)" % (LMAX, tot, fails))
    print("first failures (L, p, x, class):", first)


def run_rand(LMAX, N, seed):
    rng = random.Random(seed)
    allp = primes_upto(LMAX)
    fails = {r: 0 for r in RULES}
    first = {r: None for r in RULES}
    for _ in range(N):
        L = rng.randrange(30, LMAX + 1)
        p = rng.choice([q for q in allp if 5 <= q <= L // 2])
        small = [q for q in allp if q < p]
        dem = demands(L, small)
        kind = rng.randrange(3)
        if kind == 0:
            x = rng.randrange(10 ** 12)
        else:
            x, mod = 0, 1
            for q in small:
                qa = q
                while qa * q <= L:
                    qa *= q
                r0 = rng.randrange(qa) if kind == 1 else (qa - rng.randrange(1, min(qa, L) + 1)) % qa
                while x % qa != r0:
                    x += mod
                mod *= qa
                if mod > 10 ** 30:
                    break
        for r in RULES:
            bad = greedy(L, x, small, dem, r)
            if bad:
                fails[r] += 1
                if first[r] is None:
                    first[r] = (L, p, x, bad)
    print("sampled L<=%d: %d windows, failures %s" % (LMAX, N, fails))
    print("first failures (L, p, x, class):", first)


if __name__ == "__main__":
    if sys.argv[1] == "exh":
        run_exh(int(sys.argv[2]))
    else:
        run_rand(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
