"""Exact tests of the hybrid construction (reduction theorem).

For each instance (A, x):
  * build the hybrid cover B (LP-rounding on the Y-smooth part S, two interval
    elements per element with a prime factor >= Y);
  * verify prod(A) | prod(B) exactly;
  * check the size accounting  |B| <= |B_S| + 2|T|  and  |B_S| < tau*(S) + #primes(S) + 1e-6;
  * record tau*(S)/|S| (the hinge inequality with threshold 2 predicts <= 2).
"""
import sys, random, math, itertools
from lib708 import *


def es_instance(P_lo, ell, r=2, rng=None):
    """Erdos-Suranyi-type: ell primes just above P_lo, A = all r-fold products,
    window centred on a common multiple with exact valuation 1."""
    ps = [p for p in primes_upto(4 * P_lo) if p >= P_lo][:ell]
    A = sorted(math.prod(c) for c in itertools.combinations(ps, r))
    M = A[-1]
    x = centred_shift(M, ps, M // 2, rng)
    return A, x


def run(name, gen, trials, rng, exact_limit=0):
    worst_ratio = 0.0
    worst_B = 0.0
    cnt = 0
    for _ in range(trials):
        A, x = gen(rng)
        A = sorted(set(A))
        if len(A) < 2:
            continue
        res = hybrid_cover(A, x)
        n, s, t = res["n"], res["s"], res["t"]
        assert res["B"] <= res["BS"] + 2 * t
        assert res["BS"] < res["tau"] + res["nprimes"] + 1e-6 or res["BS"] == 0
        if s:
            worst_ratio = max(worst_ratio, res["tau"] / s)
        worst_B = max(worst_B, res["B"] / n)
        cnt += 1
        if exact_limit and res["M"] <= exact_limit:
            g, B, proven = ilp_cover(A, x, time_limit=20)
            if g is not None:
                assert g <= res["B"]
    print(f"{name:34s} instances={cnt:5d}  max tau*(S)/|S| = {worst_ratio:.4f}   max |B|/n = {worst_B:.4f}")
    sys.stdout.flush()


def gen_random(M, n):
    def g(rng):
        A = rng.sample(range(2, M + 1), n)
        A.append(M)
        return A, random_shift(M, rng)
    return g


def gen_smooth(M, n, y):
    sm = [a for a in range(2, M + 1) if largest_prime_factor(a) <= y]
    def g(rng):
        A = rng.sample(sm, min(n, len(sm)))
        return A, random_shift(max(A), rng)
    return g


def gen_centre(M, n):
    """Window with a highly divisible centre: x + M//2 divisible by many small
    prime powers; A = random divisors-rich numbers."""
    def g(rng):
        ps = primes_upto(int(M ** 0.5) + 5)
        moduli = []
        for p in ps:
            q = p
            while q * p <= M and rng.random() < 0.7:
                q *= p
            moduli.append(q)
        N = math.prod(moduli)
        cand = [a for a in range(2, M + 1) if N % a == 0]
        if len(cand) < 3:
            cand = list(range(2, M + 1))
        A = rng.sample(cand, min(n, len(cand)))
        Mx = max(A)
        x = centred_shift(Mx, moduli, Mx // 2, rng)
        return A, x
    return g


if __name__ == "__main__":
    rng = random.Random(708)
    run("random M=300 n=12", gen_random(300, 12), 300, rng, exact_limit=300)
    run("random M=2000 n=40", gen_random(2000, 40), 100, rng)
    run("random M=2000 n=400", gen_random(2000, 400), 40, rng)
    run("7-smooth M=3000 n=60", gen_smooth(3000, 60, 7), 100, rng)
    run("13-smooth M=5000 n=150", gen_smooth(5000, 150, 13), 60, rng)
    run("31-smooth M=5000 n=400", gen_smooth(5000, 400, 31), 40, rng)
    run("centre M=1000 n=30", gen_centre(1000, 30), 150, rng, exact_limit=1000)
    run("centre M=4000 n=120", gen_centre(4000, 120), 60, rng)
    for P, ell, r in [(17, 3, 2), (53, 5, 2), (101, 8, 2), (211, 12, 2), (23, 5, 3), (31, 7, 3)]:
        def g(rng, P=P, ell=ell, r=r):
            return es_instance(P, ell, r, rng)
        run(f"Erdos-Suranyi P>={P} ell={ell} r={r}", g, 3, rng)
