"""Condition (R) of Proposition 9.22, computed exactly.

For a prime q0 let Phi(l) be the number of integers in [1, l] with no prime factor
below q0, and Zmin(l) the smallest number of such integers in l consecutive
integers. The deficit D(l) = Phi(l) - Zmin(l) depends only on l modulo the product
P0 of the primes below q0.

(R) for the pair (q0, p), q0 < p primes:  D(l) <= A(l) for every l >= 1, where
A(l) = number of integers in [1, l] all of whose prime factors lie in [q0, p)
(1 is counted).

Proposition 9.22: if (R) holds for every prime q0 < p, then Statement (M) holds
for the prime p, for every length and every window.

  python hinge28.py QMAX PMAX [LCAP]
For q0 with P0 too large the deficits are computed only for l <= LCAP and the
result for that q0 is reported as partial.
"""
from __future__ import annotations

import sys

import numpy as np


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(n + 1) if s[i]]


def deficits(q0, small, lmax):
    """D[l] for 1 <= l <= lmax (exact: all window positions modulo P0)."""
    P0 = 1
    for r in small:
        P0 *= r
    n = P0 + lmax + 1
    rough = np.ones(n + 1, dtype=np.int32)
    rough[0] = 0
    for r in small:
        rough[r::r] = 0          # index i = integer i; multiples of r are not rough
    # note: rough[i] for i >= 1 means "i has no prime factor below q0"
    C = np.concatenate(([0], np.cumsum(rough[1:])))   # C[i] = rough numbers in [1, i]
    D = np.zeros(lmax + 1, dtype=np.int64)
    starts = np.arange(0, P0)                           # window {s+1..s+l}
    for l in range(1, lmax + 1):
        zmin = int((C[starts + l] - C[starts]).min())
        D[l] = int(C[l]) - zmin
    return P0, D


def allowance(q0, p, lmax, allp):
    mid = [r for r in allp if q0 <= r < p]
    ok = np.zeros(lmax + 1, dtype=np.int8)
    ok[1] = 1
    for m in range(2, lmax + 1):
        for r in mid:
            if m % r == 0:
                ok[m] = ok[m // r]
                break
    return np.cumsum(ok)


def main():
    QMAX = int(sys.argv[1])
    PMAX = int(sys.argv[2])
    LCAP = int(sys.argv[3]) if len(sys.argv) > 3 else 4000
    allp = primes_upto(PMAX + 50)
    good_all = {}
    for q0 in [q for q in allp if q <= QMAX]:
        small = [r for r in allp if r < q0]
        P0 = 1
        for r in small:
            P0 *= r
        full = P0 <= 40000
        lmax = min(2 * P0, 60000) if full else LCAP
        P0, D = deficits(q0, small, lmax) if P0 * lmax <= 4_000_000_000 else (P0, None)
        if D is None:
            print("q0=%d: period %d too large, skipped" % (q0, P0))
            continue
        dmax = int(D.max())
        res = []
        for p in [r for r in allp if q0 < r <= PMAX]:
            A = allowance(q0, p, lmax, allp)
            bad = np.nonzero(D[1:] > A[1:])[0]
            if len(bad) == 0:
                # beyond lmax: D repeats with period P0 and A does not decrease
                tail_ok = full and int(A[P0]) >= dmax
                res.append((p, "holds" if (full and tail_ok) else ("holds for l <= %d" % lmax)))
            else:
                l0 = int(bad[0]) + 1
                res.append((p, "FAILS first at l=%d (deficit %d, allowance %d)" % (l0, int(D[l0]), int(A[l0]))))
            good_all.setdefault(p, []).append((q0, res[-1][1]))
        print("q0=%d (period %d, largest deficit %d, %s):" % (q0, P0, dmax, "all l" if full else "l <= %d only" % lmax))
        for p, r in res:
            print("    p=%d: %s" % (p, r))
    print()
    for p in sorted(good_all):
        need = [q for q in allp if q < p]
        have = dict(good_all[p])
        status = [have.get(q, "not computed") for q in need]
        if all(s == "holds" for s in status):
            print("p=%d: (R) holds for every q0 < p  =>  (M) holds for p" % p)
        else:
            first_bad = next((q, s) for q, s in zip(need, status) if s != "holds")
            print("p=%d: not settled by (R) (q0=%d: %s)" % (p, first_bad[0], first_bad[1]))


if __name__ == "__main__":
    main()
