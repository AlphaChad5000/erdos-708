"""Exploration: does an induction on the window length close for the 0/1 hinge inequality?

Notation: P a set of primes; for a set R of primes and L >= 0,
  z0(L; R)  = #{u <= L : no prime of R divides u},
  z2(L; R)  = #{u <= L : at least two distinct primes of R divide u}.
The instance (M, P) is "thick" if z2(M; P) >= z0(M; P); then the inequality holds for every window.
If it is not thick, the induction needs, for every pair q < p in P such that some r in P with q < r < p
has r <= L = floor(M/(q p)):

  (D)   z0(L; P_{<p} minus {q})  >=  z2(L; P_{<q})  +  #P_{<q} .

This script searches for instances (M, P) that are not thick and violate (D) for some pair.

usage: python hinge03.py [mode] [Mmax] [seed]
   mode = small : every subset of the primes up to 31, M up to Mmax
   mode = rand  : random subsets of the primes up to M
"""
import sys, random, itertools
from hinge01 import primes_upto


def tables(M, P):
    """om[u] = number of distinct primes of P dividing u; small[u] = index (in sorted P) of smallest such prime or -1"""
    om = [0] * (M + 1)
    for p in P:
        for u in range(p, M + 1, p):
            om[u] += 1
    return om


def check(M, P):
    P = sorted(P)
    om = tables(M, P)
    z0 = sum(1 for k in range(1, M + 1) if om[k] == 0)
    z2 = sum(1 for k in range(1, M + 1) if om[k] >= 2)
    if z2 >= z0:
        return "thick", None
    # prefix counts: cntQ[i][u] = number of primes among P[:i] dividing u  (built incrementally)
    Lmax = M // (P[0] * P[1]) if len(P) >= 2 else 0
    if Lmax < 1:
        return "thin", None
    worst = None
    pref = [0] * (Lmax + 1)                       # omega w.r.t. P[:i]
    prefs = []
    for i, q in enumerate(P):
        prefs.append(pref[:])                     # omega w.r.t. P_{<q}
        for u in range(q, Lmax + 1, q):
            pref[u] += 1
    for i, q in enumerate(P):
        oq = prefs[i]
        for j in range(i + 2, len(P)):            # need at least one prime strictly between
            p = P[j]
            L = M // (q * p)
            if L < P[i + 1]:                      # no r in (q,p) with r <= L
                break
            op = prefs[j]                         # omega w.r.t. P_{<p}; subtract the contribution of q
            lhs = sum(1 for u in range(1, L + 1) if op[u] - (1 if u % q == 0 else 0) == 0)
            rhs = sum(1 for u in range(1, L + 1) if oq[u] >= 2) + i
            if lhs < rhs:
                d = rhs - lhs
                if worst is None or d > worst[0]:
                    worst = (d, q, p, L, lhs, rhs, z0, z2)
    return "thin", worst


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "small"
    Mmax = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rng = random.Random(seed)
    n = thin = bad = 0
    examples = []
    if mode == "small":
        pr = primes_upto(31)
        for M in list(range(8, 120)) + list(range(120, Mmax + 1, 7)):
            for k in range(3, len(pr) + 1):
                for P in itertools.combinations(pr, k):
                    n += 1
                    st, w = check(M, P)
                    if st == "thin":
                        thin += 1
                        if w:
                            bad += 1
                            if len(examples) < 12:
                                examples.append((M, P, w))
    else:
        for _ in range(Mmax * 40):
            M = rng.randint(30, Mmax)
            pr = primes_upto(M)
            k = rng.randint(3, min(len(pr), rng.choice([4, 6, 10, 20, 60])))
            style = rng.random()
            if style < 0.4:
                P = rng.sample(pr, k)
            elif style < 0.7:                     # a band of consecutive primes
                a = rng.randrange(0, len(pr) - k + 1)
                P = pr[a:a + k]
            else:                                 # a few small primes plus a band
                a = rng.randrange(0, len(pr) - k + 1)
                P = set(pr[a:a + k]) | set(rng.sample(pr[:8], rng.randint(0, 3)))
            n += 1
            st, w = check(M, sorted(P))
            if st == "thin":
                thin += 1
                if w:
                    bad += 1
                    if len(examples) < 12:
                        examples.append((M, tuple(sorted(P)), w))
    print("mode %s, M up to %d: %d instances, %d not thick, of those %d violate (D) for some pair" % (mode, Mmax, n, thin, bad))
    for e in examples:
        print("   M=%d P=%s  worst (deficit, q, p, L, lhs, rhs, z0, z2) = %s" % (e[0], e[1], e[2]))


if __name__ == "__main__":
    main()
