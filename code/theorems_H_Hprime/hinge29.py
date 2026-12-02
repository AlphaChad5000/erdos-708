"""Proposition 9.22 with the primes taken in any order (exact computation).

Fix a prime p and let Q be the primes below p. For a subset S of Q (the primes
that come *before* q0 in the chosen order) let T = Q \\ S. Condition (R_S):

    for every l >= 1 and every window K of l consecutive integers,
    #{j in K : gcd(j, prod S) = 1}  >=  #{t <= l : gcd(t, prod S) = 1, t not p-smooth}.

(Equivalently Phi_S(l) - Zmin_S(l) <= A_T(l), with A_T(l) the number of t <= l
made of primes of T only, 1 counted.)  The deficit is periodic in l with period
prod S and the right-hand allowance does not decrease, so l < prod S suffices.

Proposition 9.22' (the proof of 9.22 with the order of the primes permuted):
if there is an ordering pi_1, ..., pi_k of Q such that (R_S) holds for every
proper prefix S = {pi_1, ..., pi_{i-1}}, i = 1..k, then (M) holds for p.

Method: survivors s_0 < s_1 < ... (integers coprime to prod S, one period).
Every window of length l contains at least c survivors iff
G_c := max_i (s_{i+c} - s_i) <= l.  With x_c the c-th smallest integer that is
coprime to prod S and not p-smooth, (R_S) is:  G_c <= x_c for all c with x_c < prod S.

  python hinge29.py PMAX [PMIN]
prints, for each prime p in [PMIN, PMAX], which sets S satisfy (R_S), and an
ordering whose prefixes all do, if one exists.
"""
from __future__ import annotations

import itertools
import sys

import numpy as np


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(n + 1) if s[i]]


_lpf_cache = {}


def largest_prime_factor_table(n):
    if n in _lpf_cache:
        return _lpf_cache[n]
    lpf = np.ones(n + 1, dtype=np.int64)
    for q in primes_upto(n):
        lpf[q::q] = q          # increasing q, so the last write is the largest prime factor
    _lpf_cache[n] = lpf
    return lpf


def check_S(S, p, verbose=False):
    """Return (True, None) if (R_S) holds, else (False, (l, deficit, allowance))."""
    S = sorted(S)
    P = 1
    for r in S:
        P *= r
    if P == 1:
        return True, None
    idx = np.arange(P, dtype=np.int64)
    cop = np.ones(P, dtype=bool)
    for r in S:
        cop[0::r] = False
    surv = idx[cop]                      # residues in [1, P) coprime to P
    phi = len(surv)
    ext = np.concatenate([surv, surv + P, surv + 2 * P])
    # x_c: integers t in [1, P) coprime to P and not p-smooth
    lpf = largest_prime_factor_table(P)
    t = idx[1:]
    xs = t[cop[1:] & (lpf[1:P] >= p)]
    for c, xc in enumerate(xs, start=1):
        # G_c = max_i (s_{i+c} - s_i)
        Gc = int((ext[c : c + phi] - ext[:phi]).max())
        if Gc > xc:
            # first failing length is l = xc (window of length xc with < c survivors)
            l = int(xc)
            if verbose:
                pass
            return False, (l, c)
    return True, None


def main():
    PMAX = int(sys.argv[1])
    PMIN = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    for p in [q for q in primes_upto(PMAX) if q >= PMIN]:
        Q = [q for q in primes_upto(p - 1)]
        k = len(Q)
        good = {frozenset(): True}
        fail = {}
        # sets in order of size; only sets reachable through a chain of good sets matter
        reach = {frozenset()}
        for size in range(1, k):
            new = set()
            for S in itertools.combinations(Q, size):
                fs = frozenset(S)
                if not any((fs - {r}) in reach for r in fs):
                    continue
                ok, info = check_S(fs, p)
                good[fs] = ok
                if ok:
                    new.add(fs)
                else:
                    fail[fs] = info
            reach |= new
            print("p=%d size %d: good %s ; bad %s" % (
                p, size,
                sorted(sorted(s) for s in new),
                sorted((sorted(s), fail[s]) for s in fail if len(s) == size)), flush=True)
        top = [s for s in reach if len(s) == k - 1]
        if top:
            # reconstruct an ordering
            S = top[0]
            order = [next(iter(set(Q) - S))]
            while S:
                r = next(r for r in sorted(S) if (S - {r}) in reach)
                order.append(r)
                S = S - {r}
            order.reverse()
            print("p=%d: ORDER FOUND %s  =>  (M) holds for p=%d" % (p, order, p), flush=True)
        else:
            print("p=%d: no ordering works" % p, flush=True)


if __name__ == "__main__":
    main()
