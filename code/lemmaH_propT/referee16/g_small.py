"""Sanity check of the final statement of Proposition T on tiny instances (exact g(A, x)).

g(A, x) = least |B|, B subset of I = {x+1..x+M}, prod A | prod B, computed exactly by a DP over the
remaining prime-exponent demand. For all A subset of [2, M] with |A| = n, max A = M and every element
with Omega <= 3, and all x in [0, XMAX), compare with 2n + pi(Y-1), Y least integer >= 3 with
Y - pi(Y-1) >= 2n. (The bound is generous for small n; this is only a sanity check.)
usage: python g_small.py NMAX MMAX XMAX
"""
import sys, time, itertools
from common16 import factor_trial, primes_upto

NMAX, MMAX, XMAX = (int(v) for v in sys.argv[1:4])
LOG = open(f"g_small_{NMAX}_{MMAX}_{XMAX}.log", "w")


def log(*a):
    s = " ".join(str(v) for v in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def pi(n):
    return len(primes_upto(n)) if n >= 2 else 0


def Ybound(n):
    Y = 3
    while Y - pi(Y - 1) < 2 * n:
        Y += 1
    return Y, 2 * n + pi(Y - 1)


fac = {k: factor_trial(k) for k in range(2, MMAX + XMAX + 2)}


def g_exact(A, x, M):
    dem = {}
    for a in A:
        for q in fac[a]:
            dem[q] = dem.get(q, 0) + 1
    qs = sorted(dem)
    start = tuple(dem[q] for q in qs)
    dp = {start: 0}
    for b in range(x + 1, x + M + 1):
        f = fac[b] if b >= 2 else []
        v = tuple(f.count(q) for q in qs)
        if not any(v):
            continue
        new = dict(dp)
        for s, c in dp.items():
            s2 = tuple(max(0, si - vi) for si, vi in zip(s, v))
            if new.get(s2, 10 ** 9) > c + 1:
                new[s2] = c + 1
        dp = new
    return dp.get(tuple(0 for _ in qs))


t0 = time.time()
tot = 0
worst = {}
viol = 0
for n in range(1, NMAX + 1):
    Y, bound = Ybound(n)
    for M in range(2, MMAX + 1):
        if len(fac[M]) > 3:
            continue
        pool = [k for k in range(2, M) if len(fac[k]) <= 3]
        for rest in itertools.combinations(pool, n - 1):
            A = list(rest) + [M]
            for x in range(XMAX):
                g = g_exact(A, x, M)
                tot += 1
                if g is None or g >= bound:
                    viol += 1
                    log("VIOLATION", A, x, g, bound)
                if n not in worst or g > worst[n][0]:
                    worst[n] = (g, A, x)
    log(f"n={n}: Y={Y}, bound 2n+pi(Y-1)={bound}, largest g found {worst.get(n)}")
log(f"instances {tot}, violations {viol}, time {time.time() - t0:.0f}s")
LOG.close()
