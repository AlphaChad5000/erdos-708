"""Does a statement about the integers up to M alone imply the 0/1 hinge inequality for every window?

For a set P of primes and M >= 1 put, for q < p in P,  L = floor(M/(q p))  and
   lower(q,p) = max(0, L - sum_{r in P, r<q} (floor(L/r) + 1)),
which is a lower bound, valid in EVERY window of length M, for
   sigma(q,p) = #{b in window : q is the smallest prime of P dividing b, and p | b}      (Lemma 9.4(i)).
Lemma 9.3 gives  sum_b (omega_P(b)-1)^+ = sum_{q<p} sigma(q,p)  and  sum_{k<=M} (omega_P(k)-2)^+ =: F.
Hence the inequality holds in every window of length M as soon as

   (S)    sum_{q<p} lower(q,p)  >=  F ,

and also (Corollary 9.1) as soon as the instance is thick:  z2 >= z0, where z0, z2 count the k <= M with
no prime, resp. at least two distinct primes, from P.   This script searches for (M, P) with NEITHER.

usage: python hinge04.py family [size] [seed]
   family = small : all subsets (>= 3 primes) of the primes up to 31
            rand  : random sets
            band  : all primes in a band (a, b], optionally with extra primes; M up to a few million
            tune  : bands whose density sum is near the thick threshold
"""
import sys, random, itertools, math
from hinge01 import primes_upto


def stats(M, P):
    """returns z0, z2, F  for the sorted prime list P"""
    om = bytearray(M + 1)
    for p in P:
        if p > M:
            break
        for u in range(p, M + 1, p):
            om[u] += 1
    z0 = om.count(0) - 1                      # index 0 is not an integer of [1, M]
    z1 = om.count(1)
    z2 = M - z0 - z1
    F = 0
    for t in range(3, max(om) + 1):
        F += (t - 2) * om.count(t)
    return z0, z2, F


def lhs_S(M, P):
    tot = 0
    for i, q in enumerate(P):
        if q * q >= M:
            break
        for j in range(i + 1, len(P)):
            L = M // (q * P[j])
            if L == 0:
                break
            v = L - i
            if v <= 0:
                break                         # larger p gives smaller L
            for r in P[:i]:
                if r > L:
                    break
                v -= L // r
                if v <= 0:
                    break
            if v > 0:
                tot += v
    return tot


def verdict(M, P):
    z0, z2, F = stats(M, P)
    if F == 0:
        return "trivial", (z0, z2, F, 0)
    if z2 >= z0:
        thick = True
    else:
        thick = False
    S = lhs_S(M, P)
    if S >= F:
        return ("both" if thick else "S"), (z0, z2, F, S)
    return ("thick" if thick else "NEITHER"), (z0, z2, F, S)


def main():
    fam = sys.argv[1] if len(sys.argv) > 1 else "small"
    size = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rng = random.Random(seed)
    count = {}
    bad = []
    closest = None                               # smallest S/F among instances that are not thick

    def record(M, P):
        nonlocal closest
        v, (z0, z2, F, S) = verdict(M, P)
        count[v] = count.get(v, 0) + 1
        if v == "NEITHER" and len(bad) < 15:
            bad.append((M, tuple(P) if len(P) <= 14 else (P[0], "...", P[-1], len(P)), z0, z2, F, S))
        if v == "S" and F > 0:
            ratio = S / F
            if closest is None or ratio < closest[0]:
                closest = (round(ratio, 3), M, tuple(P) if len(P) <= 14 else (P[0], "...", P[-1], len(P)), z0, z2, F, S)

    if fam == "small":
        pr = primes_upto(31)
        for M in list(range(8, 130)) + list(range(130, size + 1, 7)):
            for k in range(3, len(pr) + 1):
                for P in itertools.combinations(pr, k):
                    record(M, list(P))
    elif fam == "rand":
        for _ in range(size):
            M = rng.randint(30, 40000)
            pr = primes_upto(min(M, 3000))
            k = rng.randint(3, min(len(pr), rng.choice([4, 6, 10, 20, 60, 150])))
            st = rng.random()
            if st < 0.4:
                P = sorted(rng.sample(pr, k))
            elif st < 0.7:
                a = rng.randrange(0, len(pr) - k + 1)
                P = pr[a:a + k]
            else:
                a = rng.randrange(0, len(pr) - k + 1)
                P = sorted(set(pr[a:a + k]) | set(rng.sample(pr[:8], rng.randint(0, 3))))
            record(M, P)
    elif fam == "band":
        pr = primes_upto(1000)
        for _ in range(size):
            b = rng.choice(pr[4:])
            a = rng.choice([1, 2, 3, 4, 6, int(b ** (1 / 3)), int(b ** 0.4), int(b ** 0.5), int(b ** 0.7), b // 2])
            band = [p for p in pr if a < p <= b]
            if len(band) < 3:
                continue
            extra = rng.sample(pr[:6], rng.randint(0, 2)) if rng.random() < 0.3 else []
            P = sorted(set(band) | set(extra))
            M = int(rng.choice([b * b * 1.5, b ** 2.5, b ** 3, b ** 3 * 4, P[0] * P[1] * P[2] * rng.uniform(1, 50), rng.uniform(100, 3e6)]))
            M = max(30, min(M, 3_000_000))
            record(M, P)
    elif fam == "tune":
        pr = primes_upto(3000)
        for _ in range(size):
            # band (a, b] with sum 1/p between 0.6 and 1.6, M a power of b
            b = rng.choice([p for p in pr if p >= 20])
            lam = rng.uniform(0.6, 1.6)
            s, band = 0.0, []
            for p in reversed([p for p in pr if p <= b]):
                if s >= lam:
                    break
                band.append(p)
                s += 1.0 / p
            P = sorted(band)
            if len(P) < 3:
                continue
            M = int(min(3_000_000, b ** rng.uniform(1.5, 3.3)))
            record(M, P)
    print("family %s: %s" % (fam, dict(sorted(count.items()))))
    print("   closest instance settled by (S) only (S/F, M, P, z0, z2, F, S):", closest)
    for e in bad:
        print("   NEITHER: M=%d P=%s z0=%d z2=%d F=%d S=%d" % e)


if __name__ == "__main__":
    main()
