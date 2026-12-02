# Referee's own helper code, written from the definitions in the text.
import numpy as np
from functools import lru_cache


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return [int(v) for v in np.nonzero(s)[0]]


def omega_arr(P, N, dtype=np.int16):
    """w[b] = number of distinct primes of P dividing b, for 0<=b<=N (w[0] meaningless, set 0)."""
    w = np.zeros(N + 1, dtype=dtype)
    for p in P:
        if p <= N:
            w[p::p] += 1
    return w


def bigomega_arr(P, N, dtype=np.int16):
    w = np.zeros(N + 1, dtype=dtype)
    for p in P:
        q = p
        while q <= N:
            w[q::q] += 1
            q *= p
    return w


@lru_cache(maxsize=None)
def z0_def(L, Q):
    """number of 1<=u<=L divisible by no prime of Q (Q a tuple). Straight from the definition."""
    return sum(1 for u in range(1, L + 1) if all(u % r for r in Q))


def zc_def(L, Q):
    """(z0,z1,z2) for u<=L: divisible by exactly 0, exactly 1, at least 2 distinct primes of Q."""
    z = [0, 0, 0]
    for u in range(1, L + 1):
        t = sum(1 for r in Q if u % r == 0)
        z[min(t, 2)] += 1
    return tuple(z)


@lru_cache(maxsize=None)
def Lam_def(M, P):
    """Lambda(M;P) by the recursion in the Definition. P is a sorted tuple."""
    tot = 0
    for i, q in enumerate(P):
        for p in P[i + 1:]:
            L = M // (q * p)
            if L >= 1:
                Q = P[:i]
                tot += min(z0_def(L, Q), i + Lam_def(L, Q))
            else:
                break
    return tot


def U_def(M, P):
    """U(M;P) by direct enumeration of all D subset P, |D| even >=2, prod D <= M (no recursion).
    Returns (U, list of (D, m_D))."""
    P = tuple(P)
    out = []
    tot = 0
    n = len(P)

    # enumerate subsets by DFS in increasing order of elements, product <= M
    def rec(start, D, prod):
        nonlocal tot
        if len(D) >= 2 and len(D) % 2 == 0:
            r = D[0]
            nr = P.index(r)  # number of primes of P below r
            LD = M // prod
            mD = min(nr, z0_def(LD, P[:nr]))
            tot += mD
            out.append((tuple(D), mD))
        for j in range(start, n):
            np_ = prod * P[j]
            if np_ > M:
                break
            D.append(P[j])
            rec(j + 1, D, np_)
            D.pop()

    rec(0, [], 1)
    return tot, out
