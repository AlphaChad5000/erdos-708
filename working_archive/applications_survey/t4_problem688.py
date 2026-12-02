"""Problem #688 test: does the window lower bound T4 (Theorem D + Lemma 9.8 of the 708 note),

    #{k in K : no prime factor in Q} >= z0(L; Q) - |Q| - Lambda(L; Q)   (K any L consecutive integers),

prove that the primes in (n^eps, n] cannot cover an interval of length n for some eps < 1/e,
i.e. improve the trivial union-bound threshold eps_n <= 1/e + o(1)?

(By CRT, a choice of classes a_p (p in Q) covering [1, n] is the same as a window of n consecutive
integers each divisible by a prime of Q; so #688 asks for the least eps with a Q-free element in
every window of length n.)

Lambda(M; P) = sum_{q<p in P, L=M//(qp)>=1} min( z0(L; P_<q), n_q + Lambda(L; P_<q) ), n_q = |P_<q|.
Here P = primes in (y, n], so P_<q = primes in (y, q).

Usage: python -I t4_problem688.py n   (prints, for a grid of y, the T4 bound and the union bound)
"""
import sys, math
from functools import lru_cache
import numpy as np


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0].tolist()


def run(n, y):
    pr = primes_upto(n)
    Q = [p for p in pr if p > y]
    idx = {p: i for i, p in enumerate(Q)}       # n_q = idx[q]
    Lmax = n // (Q[0] * Q[1]) if len(Q) > 1 else 0
    # s(u) = least prime factor of u that exceeds y (inf if none), for u <= Lmax
    INF = 10 ** 18
    s = [INF] * (Lmax + 1)
    for p in Q:
        if p > Lmax: break
        for m in range(p, Lmax + 1, p):
            if s[m] == INF: s[m] = p
    # z0(L; (y,q)) = #{u <= L : s(u) >= q}
    def z0(L, q):
        return sum(1 for u in range(1, L + 1) if s[u] >= q)

    @lru_cache(maxsize=None)
    def z0c(L, q):
        return z0(L, q)

    @lru_cache(maxsize=None)
    def lam(M, qi):
        """Lambda(M; primes of Q with index < qi), i.e. primes in (y, Q[qi])."""
        tot = 0
        for a in range(qi):
            q = Q[a]
            if q * Q[min(a + 1, qi - 1)] > M or a + 1 >= qi: break
            for b in range(a + 1, qi):
                p = Q[b]
                L = M // (q * p)
                if L < 1: break
                tot += min(z0c(L, q), a + lam(L, a))
        return tot

    # outer level: M = n, P = all of Q
    LAM = 0
    for a, q in enumerate(Q):
        if a + 1 >= len(Q) or q * Q[a + 1] > n: break
        for b in range(a + 1, len(Q)):
            p = Q[b]
            L = n // (q * p)
            if L < 1: break
            LAM += min(z0c(L, q), a + lam(L, a))
    # z0(n; Q) = #{u <= n : no prime factor > y} = Psi(n, y)
    sm = np.ones(n + 1, dtype=bool); sm[0] = False
    for p in Q:
        sm[p::p] = False
    z0n = int(sm.sum())
    union = n - sum(-(-n // p) for p in Q)      # n - sum ceil(n/p): lower bound valid in every window
    return z0n, len(Q), LAM, z0n - len(Q) - LAM, union


if __name__ == "__main__":
    n = int(sys.argv[1])
    ys = [int(t) for t in sys.argv[2:]] if len(sys.argv) > 2 else None
    if ys is None:
        ys = sorted(set(int(round(n ** e)) for e in [0.24, 0.26, 0.28, 0.30, 0.32, 0.333, 0.35, 0.36, 0.368, 0.375, 0.38, 0.40]))
    print(f"n={n}")
    print(" y      eps    z0=Psi(n,y)  |Q|     Lambda   T4bound   unionbound")
    for y in ys:
        z0n, nq, LAM, B, U = run(n, y)
        print(f"{y:5d} {math.log(y)/math.log(n):.4f} {z0n:10d} {nq:8d} {LAM:9d} {B:9d} {U:10d}")
