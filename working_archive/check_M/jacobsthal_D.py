"""Jacobsthal's function from Theorem D (Section 9.7), and a test of Theorem D.

Theorem D with Lemma 9.8 says: every window of L consecutive positive integers contains at
least  z0(L; Q) - |Q| - Lambda(L; Q)  integers with no prime factor in Q.  So if that number
is >= 1, every L consecutive integers contain one coprime to prod Q, i.e. j(prod Q) <= L,
where j is Jacobsthal's function.

For Q = the first k primes, j(p_k#) is known exactly (OEIS A048670, k <= 71). If the bound
ever came out below the known value, Theorem D would be false. Otherwise the ratio
bound / truth says how good the bound is.

  python jacobsthal_D.py KMAX LMAX
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from hinge08 import Inst  # noqa: E402
from hinge01 import primes_upto  # noqa: E402

# OEIS A048670, a(1..58): Jacobsthal function of the k-th primorial.
A048670 = [2, 4, 6, 10, 14, 22, 26, 34, 40, 46, 58, 66, 74, 90, 100, 106, 118, 132, 152, 174,
           190, 200, 216, 234, 258, 264, 282, 300, 312, 330, 354, 378, 388, 414, 432, 450, 476,
           492, 510, 538, 550, 574, 600, 616, 642, 660, 686, 718, 742, 762, 798, 810, 834, 858,
           876, 908, 926, 954]


def first_good_L(Q, LMAX):
    k = len(Q)
    inst = Inst(LMAX, Q)
    # z0(L; Q) for all L <= LMAX
    hit = bytearray(LMAX + 1)
    for q in Q:
        hit[q::q] = b"\x01" * len(hit[q::q])
    z0 = 0
    for L in range(1, LMAX + 1):
        if not hit[L]:
            z0 += 1
        if z0 - k < 1:
            continue
        lam = inst.lam(L, k)
        if z0 - k - lam >= 1:
            return L, z0, lam
    return None


def main():
    KMAX = int(sys.argv[1])
    LMAX = int(sys.argv[2])
    sys.setrecursionlimit(100000)
    allp = primes_upto(10 ** 5)
    print("k  p_k  true_j  bound_L  ratio  (z0, Lambda at bound)")
    for k in range(2, KMAX + 1):
        Q = list(allp[:k])
        r = first_good_L(Q, LMAX)
        truth = A048670[k - 1]
        if r is None:
            print("%2d %4d %6d   > %d" % (k, Q[-1], truth, LMAX), flush=True)
            continue
        L, z0, lam = r
        flag = "  <-- BELOW TRUTH: Theorem D would be false" if L < truth else ""
        print("%2d %4d %6d %8d %6.2f  (%d, %d)%s" % (k, Q[-1], truth, L, L / truth, z0, lam, flag), flush=True)


if __name__ == "__main__":
    main()
