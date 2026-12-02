"""Common helpers for referee16, written from the definitions in paper_under_review.md.

Nothing here is imported from elsewhere in the project.
"""
import numpy as np
from functools import lru_cache


def spf_sieve(N):
    """smallest prime factor for 0..N (spf[0]=spf[1]=0)."""
    spf = np.zeros(N + 1, dtype=np.int64)
    for i in range(2, int(N ** 0.5) + 1):
        if spf[i] == 0:
            block = spf[i * i::i]
            mask = block == 0
            block[mask] = i
            spf[i * i::i] = block
    idx = np.arange(N + 1)
    rest = (spf == 0) & (idx >= 2)
    spf[rest] = idx[rest]
    return spf


def primes_upto(N):
    s = np.ones(N + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(N ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return [int(v) for v in np.nonzero(s)[0]]


def next_prime(n):
    """least prime > n"""
    m = n + 1
    while True:
        if m >= 2 and all(m % d for d in range(2, int(m ** 0.5) + 1)):
            return m
        m += 1


def factor(n, spf):
    """prime factors of n with multiplicity, ascending."""
    out = []
    while n > 1:
        q = int(spf[n])
        out.append(q)
        n //= q
    return out


def factor_trial(n):
    out = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def Pplus_array(N, spf):
    """largest prime factor for 0..N, P+(1)=1, P+(0)=0."""
    P = np.zeros(N + 1, dtype=np.int64)
    P[1] = 1
    for n in range(2, N + 1):
        q = int(spf[n])
        m = n // q
        P[n] = max(q, P[m]) if m > 1 else q
    return P


def Pplus_array_fast(N, spf):
    P = np.zeros(N + 1, dtype=np.int64)
    P[1] = 1
    # process in increasing order: P[n] = max(spf[n], P[n//spf[n]])
    # vectorised by blocks is awkward; use the sieve of largest prime factor instead
    P = np.zeros(N + 1, dtype=np.int64)
    P[1] = 1
    s = np.ones(N + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(N ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    for q in np.nonzero(s)[0]:
        P[q::q] = q  # increasing q overwrites -> largest prime factor
    return P


def Omega_array(N, spf):
    Om = np.zeros(N + 1, dtype=np.int64)
    idx = np.arange(N + 1)
    for n in range(2, N + 1):
        Om[n] = Om[n // spf[n]] + 1
    return Om


def Omega_array_fast(N):
    Om = np.zeros(N + 1, dtype=np.int64)
    for q in primes_upto(N):
        qq = q
        while qq <= N:
            Om[qq::qq] += 1
            qq *= q
    return Om


# ---------- z0 / Lambda / U for initial segments of a sorted list H ----------

class Segments:
    """For a sorted list H of primes and a bound T, z0(t; H[:k]) for t<=T, 0<=k<=len(H)."""

    def __init__(self, H, T):
        self.H = list(H)
        self.T = T
        u = np.arange(T + 1)
        free = np.ones(T + 1, dtype=bool)
        free[0] = False
        self.cum = []
        self.cum.append(np.cumsum(free).astype(np.int64))
        for q in self.H:
            free = free & (u % q != 0)
            self.cum.append(np.cumsum(free).astype(np.int64))

    def z0(self, t, k):
        """number of 1<=u<=t divisible by no prime of H[:k]"""
        if t <= 0:
            return 0
        return int(self.cum[k][t])


def make_lambda(seg):
    """Lambda(M; H[:k]) by the recursion of the note (Section 9.7), memoised."""
    H = seg.H

    @lru_cache(maxsize=None)
    def Lam(M, k):
        tot = 0
        P = H[:k]
        for i in range(len(P)):
            q = P[i]
            if q * q > M:  # need q < p, q*p <= M -> q*q < M
                break
            for j in range(i + 1, len(P)):
                pp = P[j]
                L = M // (q * pp)
                if L < 1:
                    break
                # P_{<q} = H[:i], n_q = i
                tot += min(seg.z0(L, i), i + Lam(L, i))
        return tot

    return Lam


def enum_D(M, k, H):
    """all D subset of H[:k] with |D| even >=2 and prod(D) <= M; yields (i_min, prod, tuple)."""
    P = H[:k]
    out = []

    def rec(start, prod, chosen):
        # chosen nonempty list of indices, ascending
        if len(chosen) >= 2 and len(chosen) % 2 == 0:
            out.append((chosen[0], prod, tuple(P[c] for c in chosen)))
        for j in range(start, len(P)):
            np_ = prod * P[j]
            if np_ > M:
                break
            rec(j + 1, np_, chosen + [j])

    for i in range(len(P)):
        if P[i] * P[i] > M:
            break
        rec(i + 1, P[i], [i])
    return out


def U_value(M, k, seg):
    """U(M; H[:k]) of Lemma 9.12: sum over D of m_D = min(n_{r_D}, z0(L_D; P_{<r_D}))."""
    H = seg.H
    tot = 0
    for (i, prod, D) in enum_D(M, k, H):
        LD = M // prod
        tot += min(i, seg.z0(LD, i))
    return tot
