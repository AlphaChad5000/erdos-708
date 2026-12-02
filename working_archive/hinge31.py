"""A two-prime reduction of (M) for p = 19 (test, no proof).

Split the primes below p into S (sieved) and T = {r, s} (kept). Partition an up-set U
by the exponents of its elements at the primes of S: the elements with S-part mu form
mu * W_mu, W_mu an up-set of numbers made of r and s. This gives the exact identity

    D(U) = sum over mu of N(S, T, W_mu, J/mu),
    N(S, T, W, K) = #{j in K : gcd(j, prod S) = 1, m_T(j) in W}
                  - #{t <= |K|-ish : gcd(t, prod S) = 1, t not p-smooth, m_T(t) in W}

(K = J/mu has floor(L/mu) or that plus one elements; the sources run over t <= floor(L/mu)).
So (M) for p follows from:  N(S, T, W, K) >= 0 for every up-set W of T-numbers
and every window K   (statement (N2) for the split (S, T)).

W is a staircase in the plane of exponents (a, c) of r and s. For a fixed window the
minimum of N over all staircases is computed exactly by a dynamic programme over rows.
This script tests (N2) on random and on targeted windows.

  python hinge31.py p r s NWIN SEED [LMAX]
"""
from __future__ import annotations

import random
import sys
from math import gcd

import numpy as np

import hinge29


def cell_values(y, ell, S_prod, r, s, p_small):
    """f[a][c] for the window K = {y+1, ..., y+ell} with sources t <= ell."""
    A = 1
    while r ** A <= y + ell:
        A += 1
    C = 1
    while s ** C <= y + ell:
        C += 1
    f = np.zeros((A + 1, C + 1), dtype=np.int64)
    for j in range(y + 1, y + ell + 1):
        if gcd(j, S_prod) != 1:
            continue
        a = 0
        while j % r == 0:
            j //= r
            a += 1
        c = 0
        while j % s == 0:
            j //= s
            c += 1
        f[a, c] += 1
    for t in range(1, ell + 1):
        if gcd(t, S_prod) != 1:
            continue
        a = 0
        u = t
        while u % r == 0:
            u //= r
            a += 1
        c = 0
        while u % s == 0:
            u //= s
            c += 1
        if u > 1:            # u is coprime to every prime below p, so t is not p-smooth
            f[a, c] -= 1
    return f


def min_staircase(f):
    """min over up-sets W of the (a, c) grid of sum_{W} f.  W = {(a, c): a >= alpha(c)},
    alpha non-increasing in c, alpha(c) in {0, ..., A+1} (A+1 = empty row)."""
    A1, C1 = f.shape
    # suffix sums along a for each row c
    R = np.zeros((A1 + 1, C1), dtype=np.int64)
    for a in range(A1 - 1, -1, -1):
        R[a] = R[a + 1] + f[a]
    best_prev = None
    for c in range(C1):
        row = R[:, c]          # value of row c if alpha(c) = a (a = A1 means empty)
        if best_prev is None:
            best = row.copy()
        else:
            # alpha(c) <= alpha(c-1): best[c][a] = row[a] + min_{a' >= a} best_prev[a']
            sufmin = np.minimum.accumulate(best_prev[::-1])[::-1]
            best = row + sufmin
        best_prev = best
    return int(best_prev.min())


def worst_start(S, ell):
    P = 1
    for q in S:
        P *= q
    n = P + ell + 1
    cop = np.ones(n + 1, dtype=np.int64)
    cop[0] = 0
    for q in S:
        cop[0::q] = 0
    Cs = np.concatenate(([0], np.cumsum(cop[1:])))
    starts = np.arange(P)
    z = Cs[starts + ell] - Cs[starts]
    return int(starts[int(np.argmin(z))]), P


def main():
    p, r, s, nwin, seed = (int(v) for v in sys.argv[1:6])
    LMAX = int(sys.argv[6]) if len(sys.argv) > 6 else 1500
    rng = random.Random(seed)
    Q = hinge29.primes_upto(p - 1)
    S = [q for q in Q if q not in (r, s)]
    S_prod = 1
    for q in S:
        S_prod *= q
    print("p=%d, T={%d,%d}, S=%s; (R_S) for S alone: %s" % (p, r, s, S, hinge29.check_S(set(S), p)), flush=True)
    worst = None
    neg = 0
    tried = 0
    stats_leaf = {"row": 0, "col": 0, "both": 0}
    # bad lengths for the two leaf sets S+{r}, S+{s}
    for i in range(nwin):
        kind = rng.random()
        if kind < 0.3:
            ell = rng.randint(1, LMAX)
            y = rng.randint(0, 10 ** 9)
        else:
            # target: K/(r^a s^c) is a worst window of S+{r} or S+{s} for a bad length
            leafset = S + [r] if rng.random() < 0.5 else S + [s]
            ok, info = hinge29.check_S(set(leafset), p)
            if ok:
                ell0 = rng.randint(p, 400)
            else:
                ell0 = info[0] + rng.randint(-2, 40)
            x0, P = worst_start(sorted(leafset), ell0)
            a = rng.randint(0, 3)
            c = rng.randint(0, 2)
            m = r ** a * s ** c
            if m * ell0 > 6 * LMAX:
                a, c, m = 0, 0, 1
            # choose k so that the free prime (not in leafset) also gets a random residue
            k = rng.randint(0, 200)
            xx = x0 + P * k
            y = m * xx + rng.randint(0, m - 1) * 0
            ell = m * ell0 + rng.randint(0, m - 1)
        f = cell_values(y, ell, S_prod, r, s, p)
        v = min_staircase(f)
        # diagnostic: the leaves a fixed order would use are rays of one row or one column
        rowray = np.cumsum(f[::-1, :], axis=0)[::-1, :]   # sum_{a' >= a} f[a', c]
        colray = np.cumsum(f[:, ::-1], axis=1)[:, ::-1]   # sum_{c' >= c} f[a, c']
        if rowray.min() < 0:
            stats_leaf["row"] += 1
        if colray.min() < 0:
            stats_leaf["col"] += 1
        if rowray.min() < 0 and colray.min() < 0:
            stats_leaf["both"] += 1
        tried += 1
        if worst is None or v < worst[0]:
            worst = (v, y, ell)
        if v < 0:
            neg += 1
            if neg <= 5:
                print("  NEGATIVE: min N = %d at window y=%d, ell=%d" % (v, y, ell), flush=True)
    print("windows tested: %d; negative: %d; smallest minimum over staircases: %s" % (tried, neg, worst), flush=True)
    print("windows with a negative leaf of the fixed orders: row rays (S+{%d}) %d, column rays (S+{%d}) %d, both %d"
          % (s, stats_leaf["row"], r, stats_leaf["col"], stats_leaf["both"]), flush=True)


if __name__ == "__main__":
    main()
