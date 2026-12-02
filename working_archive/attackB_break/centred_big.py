"""(HS) on centred windows at very large L (where the adversarial search found nothing better
than centred windows in the band S >= A), for primes p >= 23.

Centred window J = N + [-a, a'], a + a' = L - 1, N divisible by high powers of all q < p.
Then m_p(N+s) = m_p(|s|) for s != 0 and N has a huge smooth part, so exactly
     E(X) = S + A - H = sum_{m <= X, m p-smooth} [Phi(floor(a/m)) + Phi(floor(a'/m)) - Phi(floor(L/m))],
     A(X) = Psi(L) - Psi(X),
Phi = number of p-rough integers (1 counted), Psi = number of p-smooth integers.
Phi is computed by Legendre's recursion with memoisation and a sieve table for small arguments.

  python centred_big.py p L1,L2,... t1,t2,...
"""
import sys
from functools import lru_cache

import numpy as np

import mlib


def make_phi(p, T=10 ** 6):
    """Phi(y) = #{1 <= n <= y : n free of all primes < p}, by Legendre's recursion
    phi(y, k) = phi(y, k-1) - phi(y // q_k, k-1) with memoisation and exact tables phi_k[y] for y <= T."""
    qs = mlib.primes_below(p)
    tabs = []
    free = np.ones(T + 1, dtype=bool)
    free[0] = False
    tabs.append(np.cumsum(free).astype(np.int64))
    for q in qs:
        free[q::q] = False
        tabs.append(np.cumsum(free).astype(np.int64))

    @lru_cache(maxsize=None)
    def phi(y, k):
        if y <= T:
            return int(tabs[k][y])
        if k == 0:
            return y
        return phi(y, k - 1) - phi(y // qs[k - 1], k - 1)

    def Phi(y):
        if y <= 0:
            return 0
        return phi(y, len(qs))

    return Phi, qs


def smooth_upto(Y, qs):
    out = []
    stack = [(1, 0)]
    while stack:
        d, j = stack.pop()
        out.append(d)
        for k in range(j, len(qs)):
            if d * qs[k] > Y:
                break
            stack.append((d * qs[k], k))
    return sorted(out)


def count_smooth(Y, qs):
    # number of qs-smooth integers <= Y (DFS count without storing)
    n = 0
    stack = [(1, 0)]
    while stack:
        d, j = stack.pop()
        n += 1
        for k in range(j, len(qs)):
            if d * qs[k] > Y:
                break
            stack.append((d * qs[k], k))
    return n


def main():
    p = int(sys.argv[1])
    Ls = [int(float(v)) for v in sys.argv[2].split(',')]
    ts = [float(v) for v in sys.argv[3].split(',')]
    Phi, qs = make_phi(p)
    for L in Ls:
        a = L // 2              # same convention as hs_search: centre at position L//2
        a2 = L - 1 - a
        psiL = count_smooth(L, qs)
        out = []
        for t in ts:
            X = int(L / t)
            ms = smooth_upto(X, qs)
            E = 0
            S = 0
            for m in ms:
                E += Phi(a // m) + Phi(a2 // m) - Phi(L // m)
            A = psiL - len(ms)
            out.append('t=%g: E/A=%.4f (A=%d)' % (t, E / A, A))
        print('p=%d L=%.3g  ' % (p, L) + '  '.join(out), flush=True)


if __name__ == '__main__':
    main()
