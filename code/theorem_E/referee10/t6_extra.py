# Test 6: (a) the recursion claimed for U in the proof of Lemma 9.12, against direct enumeration;
#         (b) the FULL map (D, v) -> prod(D)*v, v in V(D) (all of V(D), not only the first m_D): injective?
#         (c) worst ratio  min_x sum_I (omega-1)^+ / sum_{k<=M} (omega-2)^+  over all windows, small sets.
import sys, time, random, math, itertools
import numpy as np
from functools import lru_cache
from ref_common import primes_upto, omega_arr, Lam_def, U_def, z0_def

mode = sys.argv[1]
rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
T0 = time.time()
TLIM = float(sys.argv[3]) if len(sys.argv) > 3 else 200
pr = primes_upto(3000)


@lru_cache(maxsize=None)
def U_rec(M, P):
    tot = 0
    for i, q in enumerate(P):
        for p in P[i + 1:]:
            L = M // (q * p)
            if L >= 1:
                tot += min(i, z0_def(L, P[:i])) + U_rec(L, P[:i])
    return tot


def gpf(u):
    g = 1
    d = 2
    while d * d <= u:
        while u % d == 0:
            g = d
            u //= d
        d += 1
    return max(g, u) if u > 1 else g


if mode == 'urec':
    n = bad = strict = 0
    while time.time() - T0 < TLIM and n < 5000:
        k = rng.randint(2, 12)
        P = tuple(sorted(rng.sample(pr[:rng.choice([12, 30, 60])], k)))
        M = rng.randint(1, rng.choice([300, 3000, 20000]))
        U1, Ds = U_def(M, P)
        U2 = U_rec(M, P)
        lam = Lam_def(M, P)
        if U1 != U2 or lam > U1:
            bad += 1
            print('U recursion != enumeration', P, M, U1, U2, lam, flush=True)
        if lam < U1:
            strict += 1
        # full map injectivity
        seen = {}
        Pset = set(P)
        for D, mD in Ds:
            prod = math.prod(D)
            LD = M // prod
            r = D[0]
            V = [u for u in range(1, LD + 1) if gpf(u) < r and sum(1 for t in P if u % t == 0) <= 1]
            if len(V) < mD:
                bad += 1
                print('|V(D)| < m_D', P, M, D, len(V), mD, flush=True)
            for v in V:
                kk = prod * v
                if kk in seen:
                    bad += 1
                    print('FULL MAP NOT INJECTIVE', P, M, D, v, seen[kk], flush=True)
                seen[kk] = (D, v)
                if kk > M or sum(1 for t in P if kk % t == 0) < 2:
                    bad += 1
                    print('image outside target', P, M, D, v, flush=True)
        n += 1
    print('urec: instances', n, 'bad', bad, 'Lambda<U strictly in', strict, 'time', round(time.time() - T0, 1))

elif mode == 'ratio':
    base = primes_upto(31)
    worst = (float('inf'),)
    worst10 = (float('inf'),)
    cases = 0
    for k in range(2, len(base) + 1):
        for P in itertools.combinations(base, k):
            N = math.prod(P)
            if N > 1200000 or time.time() - T0 > TLIM:
                continue
            Mmax = 1200 if N <= 100000 else 400
            w = omega_arr(P, N + Mmax)
            cs = np.zeros(N + Mmax + 1, dtype=np.int64)
            np.cumsum(np.maximum(w[1:].astype(np.int32) - 1, 0), out=cs[1:])
            g = np.cumsum(np.maximum(w[:Mmax + 1].astype(np.int64) - 2, 0))
            step = 1 if N <= 100000 else 5
            for M in range(1, Mmax + 1, step):
                if g[M] == 0:
                    continue
                mn = int((cs[M:M + N] - cs[0:N]).min())
                cases += 1
                rr = mn / int(g[M])
                if rr < worst[0]:
                    worst = (rr, P, M, mn, int(g[M]))
                if g[M] >= 10 and rr < worst10[0]:
                    worst10 = (rr, P, M, mn, int(g[M]))
    print('ratio: cases with LHS>0:', cases, 'worst ratio minR/LHS (omega version):', worst, 'with LHS>=10:', worst10,
          'time', round(time.time() - T0, 1))
