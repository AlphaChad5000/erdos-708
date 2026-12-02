"""Stress test of condition (D) of hinge03.py on structured sets: all primes in a band (a, b], optionally with a
few small primes, at lengths M large compared with b^2.  These are the sets for which a heuristic (smooth-number
densities) predicts that (D) can fail while the instance is not thick.

usage: python hinge03b.py [bmax] [seed]
"""
import sys, random
from hinge01 import primes_upto
from hinge03 import check


def main():
    bmax = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = random.Random(seed)
    pr = primes_upto(4 * bmax)
    n = thin = bad = 0
    examples = []
    closest = None
    for b in range(11, bmax + 1):
        if b not in pr:
            continue
        ib = pr.index(b)
        for a in sorted(set([1, 2, 3, 4, int(b ** (1 / 3)), int(b ** 0.4), int(b ** 0.5), b // 3, b // 2])):
            band = [p for p in pr if a < p <= b]
            if len(band) < 3:
                continue
            for extra in (0, 1, 2, 3):
                P = band + pr[ib + 1: ib + 1 + extra]
                q = band[-1] if extra >= 2 else band[-3] if len(band) >= 3 else band[0]
                top = P[-1]
                base = q * top
                for mult in (1.0, 1.05, 1.2, 1.5, 2.0, 3.0, 5.0, 9.0):
                    M = int(base * max(P[min(len(P) - 1, P.index(q) + 1)], 2) * mult)
                    if M > 3_000_000:
                        continue
                    n += 1
                    st, w = check(M, P)
                    if st == "thin":
                        thin += 1
                        if w:
                            bad += 1
                            if len(examples) < 15:
                                examples.append((M, a, b, extra, len(P), w))
    print("bands up to b=%d: %d instances, %d not thick, %d of those violate (D)" % (bmax, n, thin, bad))
    for e in examples:
        print("   M=%d band (%d,%d] +%d primes, |P|=%d: (deficit, q, p, L, lhs, rhs, z0, z2) = %s" % e)


if __name__ == "__main__":
    main()
