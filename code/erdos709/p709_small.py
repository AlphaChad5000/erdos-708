"""Erdos #709: smallest Hall violators in long blocks.

A violator is a set S and a block W = x+1..x+L with L >= 2 max(S) + 1 such that the multiples of
the elements of S in W occupy fewer than |S| places. Then f(|S|) >= L / max(S) > 2.

Search: fix s = |S|, M = max(S) and L. Every element a of S is described by the offset
r_a in [1, a] of its first multiple in W (x = -r_a mod a). The offsets are consistent for some x
iff r_a = r_b mod gcd(a, b) for all pairs (CRT). The multiples of a in W are r_a, r_a + a, ... <= L.
A minimal violator is connected, so we grow S from M, each new element hitting the current union U,
and keep |U| <= s - 1.  With --relaxed the CRT condition is dropped (a purely combinatorial
relaxation: no relaxed solution means no solution).

  python p709_small.py s M1 M2 [Lextra] [--relaxed]
      Lextra: also try L = 2M+1 .. 2M+1+Lextra (largest failing L reported)
"""
from __future__ import annotations

import sys
from math import gcd


def ap(r, a, L):
    return tuple(range(r, L + 1, a))


def search(s, M, L, crt=True, want_all=False):
    found = []
    seen = set()
    cand = list(range(2, M))

    def rec(S, R, U):
        key = frozenset(zip(S, R))
        if key in seen:
            return False
        seen.add(key)
        if len(S) == s:
            found.append((tuple(S), tuple(R), tuple(sorted(U))))
            return not want_all
        budget = s - 1 - len(U)
        for a in reversed(cand):
            if a in S:
                continue
            # offsets making the AP of a hit U
            rs = set()
            for u in U:
                r = u % a
                if r == 0:
                    r = a
                rs.add(r)
            for r in sorted(rs):
                pts = ap(r, a, L)
                if len(pts) < 2:
                    continue
                new = [p for p in pts if p not in U]
                if len(new) > budget:
                    continue
                if crt and any((r - rb) % gcd(a, b) for b, rb in zip(S, R)):
                    continue
                if rec(S + [a], R + [r], U | set(new)):
                    return True
        return False

    for r0 in range(1, M + 1):
        pts = ap(r0, M, L)
        if len(pts) > s - 1:
            continue
        if rec([M], [r0], set(pts)):
            break
    return found


def main():
    s = int(sys.argv[1])
    M1, M2 = int(sys.argv[2]), int(sys.argv[3])
    Lextra = int(sys.argv[4]) if len(sys.argv) > 4 and not sys.argv[4].startswith("--") else 0
    relaxed = "--relaxed" in sys.argv
    first = None
    best = (0, None)
    for M in range(M1, M2 + 1):
        Lbest = None
        for L in range(2 * M + 1, 2 * M + 2 + Lextra):
            res = search(s, M, L, crt=not relaxed)
            if res:
                Lbest = (L, res[0])
        if Lbest:
            L, (S, R, U) = Lbest
            ratio = L / M
            if first is None:
                first = (M, L, S, R, U)
                print("first violator of size %d: M=%d L=%d S=%s offsets=%s U=%s" % (s, M, L, S, R, U), flush=True)
            if ratio > best[0]:
                best = (ratio, (M, L, S, R, U))
                print("  M=%d: failing block of length %d, ratio L/M=%.4f, S=%s offsets=%s U=%s" % (M, L, ratio, S, R, U), flush=True)
    print("s=%d M=%d..%d %s: first=%s best ratio=%.4f" % (s, M1, M2, "relaxed" if relaxed else "with CRT",
                                                         first[:3] if first else None, best[0]))


if __name__ == "__main__":
    main()
