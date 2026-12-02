# Test 1: brute force Delta(I;P) over EVERY window position x mod prod(P).
# Compare min_x Delta with z2 - Lambda (Theorem D) and with 0 (Theorem E).
import sys, time, itertools, random, math
import numpy as np
from ref_common import primes_upto, omega_arr, Lam_def, U_def

mode = sys.argv[1]
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
random.seed(seed)
T0 = time.time()
TLIM = float(sys.argv[3]) if len(sys.argv) > 3 else 420.0

stats = dict(cases=0, sets=0, viol_D=0, viol_E=0, tight_D=0, tight_E=0, viol_LU=0,
             min_slack_D=10 ** 9, min_delta=10 ** 9, maxN=0, maxM=0)
examples_tight = []


def check(P, Ms):
    P = tuple(sorted(P))
    N = 1
    for p in P:
        N *= p
    Mmax = max(Ms)
    w = omega_arr(P, N + Mmax)
    f = np.maximum(w.astype(np.int32) - 1, 0)
    cs = np.zeros(N + Mmax + 1, dtype=np.int64)
    np.cumsum(f[1:], out=cs[1:])  # cs[i] = sum_{b<=i} f[b]
    g = np.maximum(w[:Mmax + 1].astype(np.int64) - 2, 0)
    gcs = np.cumsum(g)  # gcs[M] = sum_{k<=M}(w-2)^+   (g[0]=0)
    z2cs = np.cumsum((w[:Mmax + 1] >= 2).astype(np.int64))
    z2cs[0] = 0
    stats['sets'] += 1
    stats['maxN'] = max(stats['maxN'], N)
    for M in Ms:
        # windows x=0..N-1 : sum_{b=x+1..x+M} f = cs[x+M]-cs[x]
        S = cs[M:M + N] - cs[0:N]
        mn = int(S.min()) - int(gcs[M])
        z2 = int(z2cs[M])
        lam = Lam_def(M, P)
        U, _ = U_def(M, P)
        stats['cases'] += 1
        stats['maxM'] = max(stats['maxM'], M)
        if not (0 <= lam <= U <= z2):
            stats['viol_LU'] += 1
            print('VIOL Lambda<=U<=z2', P, M, lam, U, z2, flush=True)
        if mn < z2 - lam:
            stats['viol_D'] += 1
            print('VIOL Theorem D', P, M, 'minDelta', mn, 'z2', z2, 'Lam', lam, flush=True)
        if mn < 0:
            stats['viol_E'] += 1
            print('VIOL Theorem E', P, M, 'minDelta', mn, flush=True)
        if mn == z2 - lam:
            stats['tight_D'] += 1
        if mn == 0:
            stats['tight_E'] += 1
        stats['min_slack_D'] = min(stats['min_slack_D'], mn - (z2 - lam))
        stats['min_delta'] = min(stats['min_delta'], mn)
        # x=0 sanity: Delta = z2
        assert int(S[0]) - int(gcs[M]) == z2


pr = primes_upto(400)

if mode == 'small':
    # all subsets of primes <= 29 with product <= 1e5, every M in 1..400
    base = [p for p in pr if p <= 29]
    for k in range(1, len(base) + 1):
        for P in itertools.combinations(base, k):
            N = math.prod(P)
            if N <= 100000:
                check(P, list(range(1, 401)))
elif mode == 'mid':
    # all subsets of primes <= 31 with product in (1e5, 4e6], 40 values of M each
    base = [p for p in pr if p <= 31]
    sets = []
    for k in range(1, len(base) + 1):
        for P in itertools.combinations(base, k):
            N = math.prod(P)
            if 100000 < N <= 4000000:
                sets.append(P)
    random.shuffle(sets)
    sets = sets[seed::4] if len(sys.argv) > 4 else sets
    for P in sets:
        if time.time() - T0 > TLIM:
            break
        prods = sorted({a * b for a in P for b in P if a < b})
        Ms = set(random.sample(range(1, 3000), 25))
        for d in prods:
            for t in (1, 2, 3):
                for e in (-1, 0, 1):
                    if 1 <= d * t + e <= 6000:
                        Ms.add(d * t + e)
        Ms = sorted(Ms)
        if len(Ms) > 60:
            Ms = sorted(random.sample(Ms, 60))
        check(P, Ms)
elif mode == 'bigprimes':
    # random sets with large primes (also primes above M), product <= 3e7
    while time.time() - T0 < TLIM:
        k = random.choice([2, 3, 3, 4, 4, 5, 6])
        pool = random.choice([pr, [p for p in pr if p <= 60], [p for p in pr if p >= 5],
                              [p for p in pr if 7 <= p <= 120]])
        P = tuple(sorted(random.sample(pool, k)))
        N = math.prod(P)
        if N > 30000000:
            continue
        Ms = set()
        prods = sorted({a * b for a in P for b in P if a < b})
        for d in prods + [math.prod(P[:3]) if len(P) >= 3 else 1]:
            for t in (1, 2, 3, 5):
                for e in (-1, 0, 1):
                    if 1 <= d * t + e <= 20000:
                        Ms.add(d * t + e)
        Ms |= set(random.sample(range(1, 5000), 10))
        Ms = sorted(Ms)
        if len(Ms) > 30:
            Ms = sorted(random.sample(Ms, 30))
        check(P, Ms)
elif mode == 'long':
    # few sets, M large relative to primes (M up to 50000), product <= 3e7
    cands = [(2, 3, 5, 7, 11, 13, 17), (3, 5, 7, 11, 13, 17, 19), (5, 7, 11, 13, 17, 19), (7, 11, 13, 17, 19, 23),
             (2, 3, 5, 7, 11, 13), (3, 5, 7, 11, 13), (7, 11, 13, 17, 19), (2, 5, 7, 11, 13, 17, 19),
             (11, 13, 17, 19, 23), (3, 7, 11, 13, 17, 19), (2, 3, 7, 11, 13, 17, 19), (13, 17, 19, 23, 29),
             (5, 7, 11, 13, 17, 19, 23)]
    for P in cands:
        if time.time() - T0 > TLIM:
            break
        Ms = sorted(set(random.sample(range(1, 50000), 25)) | {math.prod(P[:3]), math.prod(P[-2:]),
                                                                 math.prod(P[:4]) if math.prod(P[:4]) < 60000 else 1})
        check(P, Ms)

print(mode, seed, stats, 'time', round(time.time() - T0, 1), flush=True)
