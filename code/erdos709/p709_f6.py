"""Erdos #709: is f(6) = 3?

Lower bound family ("K_{3,2}"): left hubs l1 = t - c1, l2 = t - c2, l3 = t; right hubs r1 = 2t,
r2 = 2t + D. S = {r_j - l_i}. In the block of offsets 1..L with L = 2 r1 - l3 - 1 = 3t - 1, each
a = r_j - l_i has exactly the two multiples l_i, r_j (l_i <= a and r_j + a > L), so the six numbers
share five places. The offsets are consistent for some x iff gcd(a_ij, a_i'j') | (l_i - l_i') for
all pairs (CRT). Ratio L / max(S) = (3t - 1)/(t + D + c1) -> 3.

Upper bound: if L >= 3 max(A), every a has >= 3 multiples in the block, so a Hall violator S with
|U| = |S| - 1 needs |S| distinct differences d such that U contains a 3-term AP of difference d.
Part B counts, for small k, the largest number of such d over k-point sets.

  python p709_f6.py A        (search patterns, verify a large instance directly)
  python p709_f6.py B N      (3-AP difference counts over k-subsets of [0, N], k = 3..6)
"""
from __future__ import annotations

import itertools
import sys
from math import gcd


def crt_ok(pairs):
    """pairs: list of (a, r) meaning x = -r mod a. Pairwise consistency."""
    for (a, r), (b, s) in itertools.combinations(pairs, 2):
        if (r - s) % gcd(a, b):
            return False
    return True


def build(t, c1, c2, D):
    ls = [t - c1, t - c2, t]
    rs = [2 * t, 2 * t + D]
    S = {}
    for l in ls:
        for r in rs:
            a = r - l
            if a in S:
                return None
            S[a] = l
    L = 2 * rs[0] - ls[2] - 1
    return S, L


def solve_x(S):
    x, m = 0, 1
    for a, l in S.items():
        g = gcd(m, a)
        target = (-l) % a
        if (target - x) % g:
            return None
        lm = m // g * a
        # step x by m until x = target mod a
        step = m % a
        k = 0
        while (x + k * m - target) % a:
            k += 1
        x = (x + k * m) % lm
        m = lm
    return x


def verify(S, L, x):
    U = set()
    for a in S:
        first = (-(x + 1)) % a
        U.update(range(first, L, a))
    return len(U), len(S)


def part_A():
    found = []
    for c1 in range(2, 12):
        for c2 in range(1, c1):
            for D in range(1, 8):
                good = [t for t in range(50, 2000) if (b := build(t, c1, c2, D)) and crt_ok([(a, l) for a, l in b[0].items()])]
                if len(good) >= 3:
                    # period of the good t's
                    found.append((c1, c2, D, good[:6]))
    print("patterns with consistent t (c1, c2, D, first good t):")
    for f in found[:15]:
        print("  ", f)
    if not found:
        return
    c1, c2, D, good = found[0]
    # take a large t of the same residue class
    t0 = good[0]
    per = good[1] - good[0]
    for t in (t0 + per * 10 ** 4, t0 + per * 10 ** 6):
        b = build(t, c1, c2, D)
        if not b or not crt_ok([(a, l) for a, l in b[0].items()]):
            # find the next good t nearby
            for tt in range(t, t + 100000):
                b = build(tt, c1, c2, D)
                if b and crt_ok([(a, l) for a, l in b[0].items()]):
                    t = tt
                    break
        S, L = b
        x = solve_x(S)
        nU, nS = verify(S, L, x)
        print("t=%d: S=%s L=%d max(S)=%d ratio L/max=%.6f  |U|=%d < |S|=%d: %s" % (
            t, sorted(S), L, max(S), L / max(S), nU, nS, nU < nS))


def part_B(N):
    for k in range(3, 7):
        best = (-1, None)
        for U in itertools.combinations(range(N + 1), k):
            if U[0] != 0:
                break
            s = set(U)
            ds = set()
            for p, q in itertools.combinations(U, 2):
                d = q - p
                if q + d in s:
                    ds.add(d)
            if len(ds) > best[0]:
                best = (len(ds), U)
        print("k=%d: max #distinct 3-AP differences = %d (e.g. %s); need >= k+1 = %d for a violator" % (k, best[0], best[1], k + 1), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "A":
        part_A()
    else:
        part_B(int(sys.argv[2]))
