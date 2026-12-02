"""Term-by-term structure of condition (S) of hinge04.py.

(S) can be written as  sum_{p in P} Psi(floor(M/p); P_{<p}) >= 0  with

   Psi(l; Q) = sum_{q in Q} ( floor(l/q) - sum_{r in Q, r<q} (floor(l/(q r)) + 1) )^+   -   z2(l; Q),

where z2(l; Q) = #{u <= l : at least two distinct primes of Q divide u}.  (The first sum is a lower bound,
valid in every window of length l, for the number of elements divisible by some prime of Q.)

Questions asked here, for instances (M, P) that are NOT thick (z2(M;P) < z0(M;P)):
  (a) is every term Psi(floor(M/p); P_{<p}) >= 0 ?
  (b) is every sub-instance (floor(M/p), P_{<p}) again not thick ?
and for arbitrary (l, Q):  (c) does "not thick" imply Psi(l; Q) >= 0 ?

usage: python hinge05.py family [size] [seed]     family = small | rand | band | tune
"""
import sys, random, itertools
from hinge01 import primes_upto


def omega_counts(l, Q):
    om = bytearray(l + 1)
    for p in Q:
        if p > l:
            break
        for u in range(p, l + 1, p):
            om[u] += 1
    z0 = om.count(0) - 1
    z1 = om.count(1)
    return z0, l - z0 - z1


def union_lower(l, Q):
    tot = 0
    for i, q in enumerate(Q):
        a = l // q
        if a == 0:
            break
        v = a - i
        if v <= 0:
            continue
        for r in Q[:i]:
            if r > a:
                break
            v -= a // r
            if v <= 0:
                break
        if v > 0:
            tot += v
    return tot


def main():
    fam = sys.argv[1] if len(sys.argv) > 1 else "small"
    size = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rng = random.Random(seed)
    inst = []
    if fam == "small":
        pr = primes_upto(31)
        for M in list(range(8, 100)) + list(range(100, size + 1, 11)):
            for k in range(3, len(pr) + 1):
                for P in itertools.combinations(pr, k):
                    inst.append((M, list(P)))
    else:
        pr = primes_upto(1000)
        for _ in range(size):
            if fam == "rand":
                M = rng.randint(30, 40000)
                k = rng.randint(3, min(len(pr), rng.choice([4, 6, 10, 20, 60, 150])))
                P = sorted(rng.sample(pr, k))
            elif fam == "band":
                b = rng.choice(pr[4:])
                a = rng.choice([1, 2, 3, 4, 6, int(b ** (1 / 3)), int(b ** 0.4), int(b ** 0.5), int(b ** 0.7), b // 2])
                P = [p for p in pr if a < p <= b]
                M = int(max(30, min(1_000_000, rng.choice([b * b * 1.5, b ** 2.5, b ** 3, b ** 3 * 4, rng.uniform(100, 1e6)]))))
            else:
                b = rng.choice([p for p in pr if p >= 20])
                lam = rng.uniform(0.6, 1.6)
                s, band = 0.0, []
                for p in reversed([p for p in pr if p <= b]):
                    if s >= lam:
                        break
                    band.append(p)
                    s += 1.0 / p
                P = sorted(band)
                M = int(min(1_000_000, b ** rng.uniform(1.5, 3.3)))
            if len(P) >= 3:
                inst.append((M, P))
    n = nonthick = 0
    neg_terms = sub_thick = 0
    terms = 0
    c_fail = 0
    c_total = 0
    ex_a, ex_c = None, None
    for M, P in inst:
        n += 1
        z0, z2 = omega_counts(M, P)
        top_thick = z2 >= z0
        for i, p in enumerate(P):
            l = M // p
            if l < 2 or i == 0:
                continue
            Q = P[:i]
            y0, y2 = omega_counts(l, Q)
            psi = union_lower(l, Q) - y2
            thick = y2 >= y0
            c_total += 1
            if not thick and psi < 0:
                c_fail += 1
                if ex_c is None or psi < ex_c[0]:
                    ex_c = (psi, l, Q if len(Q) <= 12 else (Q[0], "...", Q[-1], len(Q)), y0, y2)
            if not top_thick:
                terms += 1
                if psi < 0:
                    neg_terms += 1
                    if ex_a is None or psi < ex_a[0]:
                        ex_a = (psi, M, p, P if len(P) <= 12 else (P[0], "...", P[-1], len(P)))
                if thick:
                    sub_thick += 1
        if not top_thick:
            nonthick += 1
    print("family %s: %d instances, %d not thick" % (fam, n, nonthick))
    print("  (a) negative terms Psi among the %d terms of non-thick instances: %d   worst: %s" % (terms, neg_terms, ex_a))
    print("  (b) sub-instances of non-thick instances that are thick: %d" % sub_thick)
    print("  (c) pairs (l, Q) that are not thick but have Psi < 0: %d of %d   worst: %s" % (c_fail, c_total, ex_c))


if __name__ == "__main__":
    main()
