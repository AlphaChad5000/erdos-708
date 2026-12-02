"""Helpers for experiments on Erdos Problem #708 (Erdos-Suranyi).

Notation: A = set of n integers >= 2, M = max(A), I = {x+1, ..., x+M}.
g(A, x) = least |B|, B subset of I, with prod(A) | prod(B).
All divisibility checks are exact (integer valuations); floating point is used
only inside the LP/ILP solver and every solver output is re-verified exactly.
"""
import sys, os, math, random
from fractions import Fraction
from functools import lru_cache

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "pylibs"))
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix, lil_matrix


def primes_upto(n):
    if n < 2:
        return []
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(2, n + 1) if s[i]]


@lru_cache(maxsize=None)
def factor(n):
    """Trial-division factorisation, returns tuple of (p, e)."""
    out = []
    d = 2
    m = n
    while d * d <= m:
        if m % d == 0:
            e = 0
            while m % d == 0:
                m //= d
                e += 1
            out.append((d, e))
        d += 1 if d == 2 else 2
    if m > 1:
        out.append((m, 1))
    return tuple(out)


def vp(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def demand(A):
    R = {}
    for a in A:
        for p, e in factor(a):
            R[p] = R.get(p, 0) + e
    return R


def covers(A, B):
    """Exact check that prod(A) | prod(B)."""
    R = demand(A)
    for p, need in R.items():
        have = 0
        for b in B:
            have += vp(b, p)
            if have >= need:
                break
        if have < need:
            return False
    return True


def window(x, M):
    return list(range(x + 1, x + M + 1))


def val_matrix(I, primes):
    """rows = primes, cols = elements of I, entries v_p(b)."""
    rows, cols, data = [], [], []
    x0 = I[0]
    M = len(I)
    for r, p in enumerate(primes):
        first = ((x0 + p - 1) // p) * p
        for b in range(first, x0 + M, p):
            rows.append(r)
            cols.append(b - x0)
            data.append(vp(b, p))
    return csr_matrix((data, (rows, cols)), shape=(len(primes), M), dtype=float)


def lp_cover(A, x, M=None):
    """Fractional cover LP. Returns (tau, y, primes, duals z)."""
    if M is None:
        M = max(A)
    I = window(x, M)
    R = demand(A)
    primes = sorted(R)
    if not primes:
        return 0.0, np.zeros(M), primes, np.zeros(0)
    V = val_matrix(I, primes)
    b = np.array([R[p] for p in primes], dtype=float)
    res = linprog(
        c=np.ones(M),
        A_ub=-V,
        b_ub=-b,
        bounds=[(0, 1)] * M,
        method="highs-ds",
    )
    if res.status != 0:
        raise RuntimeError("LP failed: " + res.message)
    z = -res.ineqlin.marginals
    return res.fun, res.x, primes, z


def ilp_cover(A, x, M=None, time_limit=60):
    """Exact minimum cover by MILP (HiGHS). Result re-verified exactly."""
    if M is None:
        M = max(A)
    I = window(x, M)
    R = demand(A)
    primes = sorted(R)
    V = val_matrix(I, primes)
    b = np.array([R[p] for p in primes], dtype=float)
    res = milp(
        c=np.ones(M),
        constraints=LinearConstraint(V, lb=b, ub=np.inf),
        integrality=np.ones(M),
        bounds=Bounds(0, 1),
        options={"time_limit": time_limit},
    )
    if res.x is None:
        return None, None, False
    B = [I[i] for i in range(M) if res.x[i] > 0.5]
    assert covers(A, B), "ILP output failed exact verification"
    proven = res.status == 0
    return len(B), B, proven


def largest_prime_factor(a):
    return factor(a)[-1][0]


def hybrid_cover(A, x, Y=None, verbose=False):
    """The construction behind the reduction theorem.

    Split A = S u T where T = elements having a prime factor >= Y.
    * S: fractional cover LP on the window, take the support of an optimal
      vertex (rounding up) -> B_S.
    * T: for a in T with chosen prime p_a >= Y and m_a = a / p_a:
        beta(a)  = a multiple of p_a in I, distinct for distinct a with the
                   same prime (may coincide with anything else);
        gamma(a) = a multiple of m_a in I distinct from every other element
                   used so far ("fresh").
    Y is raised until every gamma(a) can be chosen fresh.
    Returns dict with the pieces; the cover is verified exactly.
    """
    A = sorted(set(A))
    n = len(A)
    M = A[-1]
    I0 = x + 1
    if Y is None:
        Y = 2 * n
    while True:
        T = [a for a in A if largest_prime_factor(a) >= Y]
        S = [a for a in A if largest_prime_factor(a) < Y]
        if S:
            tau, y, primes, z = lp_cover(S, x, M)
            BS = [I0 + i for i in range(M) if y[i] > 1e-9]
            assert covers(S, BS), "rounded LP support does not cover S"
            nprimes = len(primes)
        else:
            tau, BS, nprimes = 0.0, [], 0
        used = set(BS)
        # beta: per prime, distinct multiples
        beta = {}
        byp = {}
        for a in T:
            byp.setdefault(largest_prime_factor(a), []).append(a)
        ok = True
        for p, lst in byp.items():
            first = ((I0 + p - 1) // p) * p
            mults = list(range(first, x + M + 1, p))
            assert len(mults) >= len(lst), "fewer multiples of p in I than in [1,M]"
            for a, b in zip(lst, mults):
                beta[a] = b
        betaset = set(beta.values())
        forbidden = used | betaset
        gamma = {}
        for a in T:
            p = largest_prime_factor(a)
            m = a // p
            if m == 1:
                continue
            first = ((I0 + m - 1) // m) * m
            choice = None
            for b in range(first, x + M + 1, m):
                if b not in forbidden:
                    choice = b
                    break
            if choice is None:
                ok = False
                break
            gamma[a] = choice
            forbidden.add(choice)
        if ok:
            B = sorted(set(BS) | betaset | set(gamma.values()))
            assert covers(A, B), "hybrid cover failed exact verification"
            return dict(
                n=n, M=M, Y=Y, s=len(S), t=len(T), tau=tau, nprimes=nprimes,
                BS=len(BS), B=len(B), cover=B,
            )
        Y = int(Y * 1.5) + 1


def crt_shift(conds):
    """conds: list of (residue, modulus) pairwise coprime moduli -> x mod prod."""
    x, m = 0, 1
    for r, q in conds:
        # solve x + m*t == r (mod q)
        t = ((r - x) * pow(m, -1, q)) % q
        x += m * t
        m *= q
    return x, m


def random_shift(M, rng, primes=None, extra=1):
    """Random window start: independent uniform residues modulo p^(k+extra),
    p^k <= M < p^(k+1), for every prime p <= M (or the given primes)."""
    if primes is None:
        primes = primes_upto(M)
    conds = []
    for p in primes:
        q = p
        while q * p <= M:
            q *= p
        q *= p ** extra
        conds.append((rng.randrange(q), q))
    x, m = crt_shift(conds)
    return x


def centred_shift(M, moduli, pos, rng=None):
    """x such that x+pos is divisible by each modulus in `moduli` (pairwise
    coprime prime powers q) exactly (i.e. not by q*p)."""
    conds = []
    for q in moduli:
        p = factor(q)[0][0]
        # x + pos == q * u (mod q*p) with u in 1..p-1
        u = 1 if rng is None else rng.randrange(1, p)
        conds.append(((q * u - pos) % (q * p), q * p))
    x, m = crt_shift(conds)
    return x
