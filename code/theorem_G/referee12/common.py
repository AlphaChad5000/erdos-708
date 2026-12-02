"""Shared helpers for the referee12 checks.

Everything here is written from the definitions in paper_under_review.md:
p-smooth (all prime factors < p), p-rough (all prime factors >= p),
m_p(n) (the p-smooth part), P+(n) (largest prime factor, P+(1) = 1).
"""
from __future__ import annotations

import sys

sys.setrecursionlimit(100000)

_SMALL_LIMIT = 2000


def primes_upto(n: int) -> list[int]:
    if n < 2:
        return []
    sieve = bytearray([1]) * (n + 1)
    sieve[0] = sieve[1] = 0
    i = 2
    while i * i <= n:
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(sieve[i * i :: i]))
        i += 1
    return [i for i in range(2, n + 1) if sieve[i]]


_TRIAL = primes_upto(_SMALL_LIMIT)
_fcache: dict[int, tuple[tuple[int, int], ...]] = {}


def factor(n: int) -> tuple[tuple[int, int], ...]:
    """Prime factorisation of n >= 1 as ((prime, exponent), ...) in increasing order.

    Trial division; valid for n < _SMALL_LIMIT**2 = 4 000 000.
    """
    r = _fcache.get(n)
    if r is not None:
        return r
    assert 1 <= n < _SMALL_LIMIT * _SMALL_LIMIT
    m = n
    out = []
    for q in _TRIAL:
        if q * q > m:
            break
        if m % q == 0:
            e = 0
            while m % q == 0:
                m //= q
                e += 1
            out.append((q, e))
    if m > 1:
        out.append((m, 1))
    r = tuple(out)
    _fcache[n] = r
    return r


def vq(n: int, q: int) -> int:
    e = 0
    while n % q == 0:
        n //= q
        e += 1
    return e


def Pplus(n: int) -> int:
    f = factor(n)
    return f[-1][0] if f else 1


def smooth_part(n: int, p: int) -> int:
    """m_p(n): the product of the prime powers q^v with q < p."""
    m = 1
    for q, e in factor(n):
        if q < p:
            m *= q**e
    return m


def is_smooth(n: int, p: int) -> bool:
    return Pplus(n) < p


def is_rough(n: int, p: int) -> bool:
    f = factor(n)
    return (not f) or f[0][0] >= p


def sources(L: int, p: int) -> list[int]:
    """S_p(L) = {u <= L : P+(u) >= p}."""
    return [u for u in range(1, L + 1) if Pplus(u) >= p]


def smooth_upto(L: int, p: int) -> list[int]:
    """W_p(L): the p-smooth numbers up to L."""
    return [u for u in range(1, L + 1) if Pplus(u) < p]


def kuhn(adj: dict, left: list, rng=None) -> dict:
    """Maximum bipartite matching by augmenting paths.

    adj[u] is the list of right vertices u may use.  Returns {left: right}.
    With rng the search order is shuffled, which gives varied maximum matchings.
    """
    match_r: dict = {}
    match_l: dict = {}
    order = list(left)
    nbr = {u: list(adj[u]) for u in order}
    if rng is not None:
        rng.shuffle(order)
        for u in order:
            rng.shuffle(nbr[u])

    def try_aug(u, seen) -> bool:
        for b in nbr[u]:
            if b in seen:
                continue
            seen.add(b)
            if b not in match_r or try_aug(match_r[b], seen):
                match_r[b] = u
                match_l[u] = b
                return True
        return False

    for u in order:
        # cheap greedy step first
        done = False
        for b in nbr[u]:
            if b not in match_r:
                match_r[b] = u
                match_l[u] = b
                done = True
                break
        if not done:
            try_aug(u, set())
    return match_l


def M_injection(p: int, L: int, J: list[int], rng=None):
    """Try to build the injection of Statement (M) for (p, L, J).

    Returns (phi, srcs) where phi is a dict on the matched sources.  The injection
    exists exactly when len(phi) == len(srcs).
    """
    srcs = sources(L, p)
    adj = {}
    for u in srcs:
        d = smooth_part(u, p)
        adj[u] = [b for b in J if b % d == 0]
    phi = kuhn(adj, srcs, rng)
    return phi, srcs


def check_M_map(p: int, L: int, J: list[int], phi: dict) -> bool:
    """Verify from the definition that phi is an injection S_p(L) -> J with m_p(u) | phi(u)."""
    srcs = sources(L, p)
    if set(phi.keys()) != set(srcs):
        return False
    vals = list(phi.values())
    if len(set(vals)) != len(vals):
        return False
    Jset = set(J)
    for u, b in phi.items():
        if b not in Jset or b % smooth_part(u, p) != 0:
            return False
    return True
