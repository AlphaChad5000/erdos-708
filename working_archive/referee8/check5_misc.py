# Referee check 5: side claims.
#  (a) Corollary 9.1's remark: for P = all primes <= y, y >= 5, "M large" gives S2 >= S0.  For each y find the
#      last M (up to MMAX) with S2 < S0.  Also y = 2, 3 for comparison, and the exact densities.
#  (b) Corollary R' : size of Y for c = 97/10; the chain of inequalities for condition (2) on random data.
#  (c) the Poisson threshold e^{-lam}(2+lam) = 1; the bound pi(q-1) <= (q-1)/2 for odd primes q.
import numpy as np, math, random, sys
from fractions import Fraction

def sieve(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return s

def part_a(MMAX, YMAX):
    pr = [int(p) for p in np.nonzero(sieve(YMAX))[0]]
    Om = np.zeros(MMAX + 1, dtype=np.int16)
    worst = None; rows = []
    for y in pr:
        d = y
        while d <= MMAX:
            Om[d::d] += 1; d *= y
        Om[0] = 0
        diff = np.cumsum((Om[1:] >= 2).astype(np.int64) - (Om[1:] == 0).astype(np.int64))   # S2 - S0 at M = 1..MMAX
        bad = np.nonzero(diff < 0)[0]
        last = int(bad[-1]) + 1 if len(bad) else 0
        rows.append((y, last, len(bad)))
        if y >= 5 and (worst is None or last > worst[1]): worst = (y, last)
    print("(a) P = primes <= y, M <= %d: last M with S2 < S0, and number of such M" % MMAX)
    for y, last, nb in rows[:8]: print("    y=%d: last bad M = %d, #bad M = %d" % (y, last, nb))
    print("    over all primes 5 <= y <= %d: max over y of last bad M = %d (at y=%d)" % (YMAX, worst[1], worst[0]))
    print("    all y>=5 have last bad M <= 3:", all(last <= 3 for y, last, nb in rows if y >= 5))
    for P in ([2], [2, 3], [2, 3, 5], [2, 3, 5, 7]):
        d0 = Fraction(1); lam = Fraction(0)
        for p in P: d0 *= Fraction(p - 1, p); lam += Fraction(1, p)
        # density of Omega_P = 1 is d0*lam, so density(S2) - density(S0) = 1 - d0*(2+lam)
        print("    densities for P=%s: S0=%s, S2=%s, S2-S0=%s" % (P, d0, 1 - d0 * (1 + lam), 1 - d0 * (2 + lam)))

def part_b():
    N = 12_000_000
    s = sieve(N); pi = np.cumsum(s)
    print("(b) least Y>=3 with Y - pi(Y-1) >= (1+8.7 theta) n   [c = 97/10]")
    for n in (100, 1000, 10 ** 4, 10 ** 5, 10 ** 6):
        for th in (0.0, 0.01, 0.1, 0.5, 1.0):
            target = (1 + 8.7 * th) * n
            Y = np.arange(3, N + 1)
            f = Y - pi[Y - 1]
            k = int(np.argmax(f >= target))
            Yv = int(Y[k]); assert f[k] >= target and (k == 0 or f[k - 1] < target)
            print("    n=%-8d theta=%-5s Y=%-9d Y/((1+8.7theta)n)=%.4f  pi(Y-1)/n=%.4f  1/ln n=%.4f" % (n, th, Yv, Yv / target, int(pi[Yv - 1]) / n, 1 / math.log(n)))
    # monotonicity of Y - pi(Y-1)
    Y = np.arange(3, N + 1); f = Y - pi[Y - 1]
    print("    Y - pi(Y-1) nondecreasing on [3, %d]: %s" % (N, bool(np.all(np.diff(f) >= 0))))
    # condition (2) under the hypotheses of Corollary R' and of 'Theorem R sharpened', random data
    rng = random.Random(3); cnt = 0
    primes = [int(p) for p in np.nonzero(s[:200000])[0]]
    for _ in range(20000):
        c = rng.choice([2.0, 2.5, 9.7, 56501 / 6400, rng.uniform(2, 12)])
        n = rng.randint(1, 400); th = rng.random()
        for variant in (0, 1):
            target = c * n if variant == 0 else (1 + (c - 1) * th) * n
            Yv = 3
            while Yv - int(pi[Yv - 1]) < target: Yv += 1
            smax = n if variant == 0 else int(math.floor(th * n))
            sS = rng.randint(0, smax); t = n - sS
            big = [p for p in primes if p >= Yv][:max(1, 3 * t + 5)]
            Tp = sorted(rng.choice(big[:rng.randint(1, len(big))]) for _ in range(t))
            for i, p in enumerate(Tp):
                Tle = sum(1 for q in Tp if q <= p)
                assert p >= c * sS + int(pi[Yv - 1]) + Tle, (c, n, th, variant, Yv, sS, p)
            # conclusions
            bound = 2 * n + (c - 2) * sS + int(pi[Yv - 1])
            if variant == 0: assert bound <= c * n + int(pi[Yv - 1]) + 1e-9
            else: assert bound <= (2 + (c - 2) * th) * n + int(pi[Yv - 1]) + 1e-9
            cnt += 1
    print("    condition (2) and the final bounds verified on %d random configurations of largest prime factors" % cnt)

def part_c():
    lo, hi = 1.0, 1.5
    for _ in range(80):
        mid = (lo + hi) / 2
        if math.exp(-mid) * (2 + mid) > 1: lo = mid
        else: hi = mid
    print("(c) root of e^{-lam}(2+lam)=1: lam = %.6f" % lo)
    s = sieve(2_000_000); pi = np.cumsum(s)
    q = np.nonzero(s)[0]; q = q[q > 2]
    print("    pi(q-1) <= (q-1)/2 for all odd primes q < 2e6: %s (equality only for q in %s)" % (bool(np.all(2 * pi[q - 1] <= q - 1)), [int(v) for v in q[2 * pi[q - 1] == q - 1]]))

if __name__ == "__main__":
    part_a(int(sys.argv[1]) if len(sys.argv) > 1 else 60000, int(sys.argv[2]) if len(sys.argv) > 2 else 60000)
    part_b()
    part_c()
