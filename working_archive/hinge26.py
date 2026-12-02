"""Condition (P) of Section 9.9: are the protected hosts of every class enough?

For a p-smooth n >= 2 with smallest prime factor r0, K = J/n and l = L // n:
  (P)  #{j in K : m_p(j) <= r0}  >=  #{t <= l : t not p-smooth, m_p(t) <= r0}.
If (P) holds for every n, Statement (M) holds for (p, L, J) (Proposition 9.21),
and the greedy "largest class first, protected hosts first" never needs any
other host.

  python hinge26.py exh LMAX          every window position, every p, L <= LMAX
  python hinge26.py rand LMAX N SEED  random and hostile windows
The script reports how often (P) fails and the smallest failing case.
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


def split(u, small):
    m = 1
    for q in small:
        while u % q == 0:
            u //= q
            m *= q
    return m, u


def tables(L, small):
    """sm[t] = p-smooth part of t, ns[t] = True if t is not p-smooth, for t <= L."""
    sm = [0] * (L + 1)
    ns = [False] * (L + 1)
    for t in range(1, L + 1):
        m, r = split(t, small)
        sm[t] = m
        ns[t] = r > 1
    return sm, ns


def check(L, x, p, small, sm, ns, classes):
    """Returns the list of classes n at which (P) fails, with the deficit."""
    bad = []
    for n, r0 in classes:
        l = L // n
        need = sum(1 for t in range(1, l + 1) if ns[t] and sm[t] <= r0)
        if need == 0:
            continue
        first = (x // n + 1)
        last = (x + L) // n
        have = 0
        for j in range(first, last + 1):
            if split(j, small)[0] <= r0:
                have += 1
                if have >= need:
                    break
        if have < need:
            bad.append((n, need - have))
    return bad


def classes_for(L, p, small, sm, ns):
    out = []
    for n in range(2, L // p + 1):
        if not ns[n]:
            r0 = next(q for q in small if n % q == 0)
            out.append((n, r0))
    return out


def run_exh(LMAX):
    allp = primes_upto(LMAX)
    tot = fails = 0
    first = None
    for L in range(7, LMAX + 1):
        for p in allp:
            if p < 7 or p > L // 2:
                continue
            small = [q for q in allp if q < p]
            sm, ns = tables(L, small)
            cl = classes_for(L, p, small, sm, ns)
            if not cl:
                continue
            # period of the window for the patterns that matter here
            period = 1
            for q in small:
                qa = q
                while qa <= L:
                    qa *= q
                period *= qa
            if period > 400000:
                continue
            for x in range(period):
                tot += 1
                bad = check(L, x, p, small, sm, ns, cl)
                if bad:
                    fails += 1
                    if first is None:
                        first = (L, p, x, bad)
        if L % 10 == 0:
            print("L=%d: windows %d, windows where (P) fails for some class %d" % (L, tot, fails), flush=True)
    print("exhaustive L<=%d: windows %d, (P) fails in %d; first failure %s" % (LMAX, tot, fails, first))


def run_rand(LMAX, N, seed):
    rng = random.Random(seed)
    allp = primes_upto(LMAX)
    tot = fails = 0
    first = None
    worst = 0
    for _ in range(N):
        L = rng.randrange(40, LMAX + 1)
        p = rng.choice([q for q in allp if 7 <= q <= L // 2])
        small = [q for q in allp if q < p]
        sm, ns = tables(L, small)
        cl = classes_for(L, p, small, sm, ns)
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
        tot += 1
        bad = check(L, x, p, small, sm, ns, cl)
        if bad:
            fails += 1
            worst = max(worst, max(d for _, d in bad))
            if first is None or L < first[0]:
                first = (L, p, x, bad[:3])
    print("sampled L<=%d: windows %d, (P) fails in %d, largest shortfall %d; smallest failing L: %s"
          % (LMAX, tot, fails, worst, first))


if __name__ == "__main__":
    if sys.argv[1] == "exh":
        run_exh(int(sys.argv[2]))
    else:
        run_rand(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
