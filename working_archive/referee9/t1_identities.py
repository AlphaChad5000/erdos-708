# Task 2.1: Lemmas 9.7, 9.8, 9.9 as exact identities, straight from the definitions.
import random, time, itertools, sys
from math import prod
from lib9 import primes_upto, om, delta_def, z_def, Z_def

zc = {}


def zz(L, R):
    key = (L, tuple(R))
    if key not in zc:
        zc[key] = z_def(L, R)
    return zc[key]


def lemma97(x, M, P):
    """returns (lhs, rhs, structural_ok)"""
    P = sorted(P)
    tot = 0
    ok = True
    I = range(x + 1, x + M + 1)
    for i, q in enumerate(P):
        Q = P[:i]
        for p in P[i + 1:]:
            d = q * p
            cof = [b // d for b in I if b % d == 0]
            L = M // d
            # I/d is a set of N(d) >= floor(M/d) consecutive positive integers
            if len(cof) < L or (cof and (cof[-1] - cof[0] != len(cof) - 1 or cof[0] < 1)):
                ok = False
            tot += Z_def(cof, Q) - zz(L, Q)[1]
    return delta_def(x, M, P), tot, ok


def lemma98(y, L, Q):
    J = range(y + 1, y + L + 1)
    z0, z1, z2 = zz(L, sorted(Q))
    e = [sum(1 for j in J if j % r == 0) - L // r for r in Q]
    if any(v not in (0, 1) for v in e):
        return False
    return Z_def(J, Q) == z0 - z2 - sum(e) + delta_def(y, L, Q)


def lemma99(M, P):
    P = sorted(P)
    lhs = 0
    sumL = 0
    for i, q in enumerate(P):
        Q = P[:i]
        for p in P[i + 1:]:
            L = M // (q * p)
            lhs += 2 * zz(L, Q)[0] - L
            sumL += L
    t = [om(k, P) for k in range(1, M + 1)]
    rhs = sumL - sum((a - 1) * (a - 2) for a in t if a >= 1)
    return lhs == rhs


def main():
    t0 = time.time()
    rnd = random.Random(20261110)
    cnt = dict(l97_exh=0, l98_exh=0, l99_exh=0, l97_rand=0, l98_rand=0, l99_rand=0, l97_mid=0)
    bad = []
    # ---- exhaustive: all subsets of primes <= 11, all M <= 20, all x mod prod(P)
    pr = [2, 3, 5, 7, 11]
    for r in range(0, len(pr) + 1):
        for P in itertools.combinations(pr, r):
            N = prod(P)
            for M in range(1, 21):
                for x in range(N):
                    a, b, ok = lemma97(x, M, P)
                    cnt['l97_exh'] += 1
                    if a != b or not ok:
                        bad.append(('97', P, M, x, a, b, ok))
                    cnt['l98_exh'] += 1
                    if not lemma98(x, M, P):
                        bad.append(('98', P, M, x))
    print('exhaustive 9.7/9.8 (primes<=11, M<=20, all x mod prod):', cnt['l97_exh'], cnt['l98_exh'],
          'bad', len(bad), 'time %.1f' % (time.time() - t0), flush=True)
    # a few more exhaustive sets with a larger prime / prime > M
    for P in [(2, 3, 13), (3, 5, 17), (2, 7, 13), (5, 7, 11, 13), (2, 3, 5, 23), (3, 7, 29), (2, 3, 5, 7, 13)]:
        N = prod(P)
        for M in range(1, 31):
            for x in range(0, N, 1 if N < 3000 else 7):
                a, b, ok = lemma97(x, M, P)
                cnt['l97_exh'] += 1
                if a != b or not ok:
                    bad.append(('97', P, M, x, a, b, ok))
                cnt['l98_exh'] += 1
                if not lemma98(x, M, P):
                    bad.append(('98', P, M, x))
    print('more exhaustive done', cnt['l97_exh'], 'bad', len(bad), 'time %.1f' % (time.time() - t0), flush=True)
    # ---- Lemma 9.9 exhaustive: all subsets of primes <= 19, M <= 150
    pr = primes_upto(19)
    for r in range(0, len(pr) + 1):
        for P in itertools.combinations(pr, r):
            for M in range(1, 151):
                cnt['l99_exh'] += 1
                if not lemma99(M, P):
                    bad.append(('99', P, M))
    print('exhaustive 9.9 (primes<=19, M<=150):', cnt['l99_exh'], 'bad', len(bad), 'time %.1f' % (time.time() - t0), flush=True)
    # ---- random, far-away windows, large primes, primes > M
    pool = primes_upto(400)
    for it in range(4000):
        k = rnd.randint(1, 10)
        if rnd.random() < 0.5:
            P = sorted(rnd.sample(pool[:25], min(k, 25)))
        else:
            P = sorted(rnd.sample(pool, k))
        M = rnd.randint(1, 250)
        x = rnd.choice([rnd.randint(0, 10 ** 6), rnd.randint(10 ** 9, 10 ** 12), rnd.randint(10 ** 15, 10 ** 18)])
        a, b, ok = lemma97(x, M, P)
        cnt['l97_rand'] += 1
        if a != b or not ok:
            bad.append(('97r', P, M, x, a, b, ok))
        cnt['l98_rand'] += 1
        if not lemma98(x, M, P):
            bad.append(('98r', P, M, x))
        cnt['l99_rand'] += 1
        if not lemma99(M, P):
            bad.append(('99r', P, M))
    # ---- windows with a common multiple of P (and of squares) in the middle
    for it in range(1500):
        k = rnd.randint(2, 9)
        P = sorted(rnd.sample(pool[:30], k))
        M = rnd.randint(2, 200)
        N = prod(P) * rnd.choice([1, 1, P[0], P[-1], P[0] * P[1]])
        c = rnd.randint(1, 10 ** 6)
        x = c * N - rnd.randint(1, M)
        if x < 0:
            continue
        a, b, ok = lemma97(x, M, P)
        cnt['l97_mid'] += 1
        if a != b or not ok:
            bad.append(('97m', P, M, x, a, b, ok))
        if not lemma98(x, M, P):
            bad.append(('98m', P, M, x))
    print('counts', cnt)
    print('violations:', len(bad))
    for b in bad[:20]:
        print('  ', b)
    print('time %.1f' % (time.time() - t0))


if __name__ == '__main__':
    main()
