# Referee 15: common helpers, written from the definitions in paper_under_review.md
# and from the definitions of Lambda / U / V(D) in Section 9.7 of the note.
from functools import lru_cache
from fractions import Fraction
import numpy as np


def primes_upto(n):
    if n < 2:
        return []
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(2, n + 1) if s[i]]


def spf_sieve(n):
    """smallest prime factor for 0..n (numpy int64)."""
    spf = np.zeros(n + 1, dtype=np.int64)
    for i in range(2, n + 1):
        if spf[i] == 0:
            spf[i::i] = np.where(spf[i::i] == 0, i, spf[i::i])
    return spf


def factor(n):
    """list of prime factors with multiplicity, ascending (trial division)."""
    out = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out.append(n)
    return out


@lru_cache(maxsize=None)
def _z0(L, Q):
    # Q sorted tuple of primes, all <= L
    if L <= 0:
        return 0
    if not Q:
        return L
    q = Q[-1]
    rest = Q[:-1]
    Lq = L // q
    return _z0(L, rest) - _z0(Lq, tuple(r for r in rest if r <= Lq))


def z0(L, Q):
    """number of u in [1, L] divisible by no prime of Q.  z0(0;Q)=0."""
    if L <= 0:
        return 0
    Qt = tuple(sorted(r for r in set(Q) if r <= L))
    return _z0(L, Qt)


def z0_brute(L, Q):
    if L <= 0:
        return 0
    a = np.ones(L + 1, dtype=bool)
    a[0] = False
    for r in set(Q):
        a[r::r] = False
    return int(a.sum())


@lru_cache(maxsize=None)
def _Lam(M, P):
    # P sorted tuple of primes, all <= M//2.  Recursion of Section 9.7:
    # Lam(M;P) = sum_{q<p in P, L_qp>=1} min( z0(L_qp; P_<q), n_q + Lam(L_qp; P_<q) )
    tot = 0
    for i in range(len(P)):
        q = P[i]
        Pq = P[:i]
        nq = i
        for p in P[i + 1:]:
            L = M // (q * p)
            if L < 1:
                break
            a = z0(L, Pq)
            b = nq + Lam(L, Pq)
            tot += min(a, b)
    return tot


def Lam(M, P):
    if M <= 0:
        return 0
    Pt = tuple(sorted(r for r in set(P) if 2 * r <= M))
    return _Lam(M, Pt)


def even_subsets(M, P):
    """all D subset of P (sorted tuple), |D| even >= 2, prod D <= M. yields (D tuple ascending, prod)."""
    P = tuple(sorted(P))
    res = []

    def rec(start, cur, prod):
        if len(cur) >= 2 and len(cur) % 2 == 0:
            res.append((tuple(cur), prod))
        for i in range(start, len(P)):
            np_ = prod * P[i]
            if np_ > M:
                break
            cur.append(P[i])
            rec(i + 1, cur, np_)
            cur.pop()

    rec(0, [], 1)
    return res


def U_val(M, P):
    """U(M;P) = sum over even D with prod<=M of m_D = min(|P_<r_D|, z0(L_D; P_<r_D))."""
    P = tuple(sorted(set(P)))
    tot = 0
    for D, prod in even_subsets(M, P):
        rD = D[0]
        Pr = tuple(r for r in P if r < rD)
        LD = M // prod
        tot += min(len(Pr), z0(LD, Pr))
    return tot


def ell(s, z):
    """l(s,z) = (s+z-1)^+ - (s-1)^+ (works for Fractions/ints/floats)."""
    a = s + z - 1
    b = s - 1
    return (a if a > 0 else 0) - (b if b > 0 else 0)


def next_prime(n):
    """smallest prime > n"""
    m = n + 1
    while True:
        if m >= 2 and all(m % d for d in range(2, int(m ** 0.5) + 1)):
            return m
        m += 1
