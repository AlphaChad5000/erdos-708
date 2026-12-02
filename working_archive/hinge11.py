"""First look beyond 0/1 weights: the weight 1/m on a set P of primes (m = 2, 3).

(H_2) for the weight z_p = 1/m on P reads   sum_{k<=M} (Omega_P(k) - 2m)^+  <=  sum_{b in I} (Omega_P(b) - m)^+ .
This script evaluates both sides in windows chosen by residues (random, centred on a common multiple, multiples
kept apart) and by a greedy choice of residues that tries to minimise the right side, and reports the smallest
difference found.  It is a search for counterexamples, not a proof of anything.

usage: python hinge11.py [seed]
"""
import sys, random
from hinge01 import primes_upto, crt_window


def omegas(lo, M, P, mult):
    """list of Omega_P (mult=True) or omega_P of lo+1..lo+M"""
    cnt = [0] * (M + 1)
    for p in P:
        pe = p
        while True:
            first = (-lo) % pe
            if first == 0:
                first = pe
            if first > M and pe > lo + M:
                break
            for i in range(first, M + 1, pe):
                cnt[i] += 1
            if not mult:
                break
            pe *= p
            if pe > lo + M:
                break
    return cnt[1:]


def side(vals, c):
    return sum(v - c for v in vals if v > c)


def greedy_x(M, P, m, rng):
    """choose residues prime by prime (largest first) to keep the multiples of different primes apart"""
    load = [0] * M
    res = {}
    for p in sorted(P, reverse=True):
        best, bestv = None, None
        cands = range(p) if p <= 64 else [rng.randrange(p) for _ in range(64)]
        for r in cands:
            v = sum(1 for i in range(r, M, p) if load[i] >= m - 1)
            if bestv is None or v < bestv:
                best, bestv = r, v
        res[p] = best
        for i in range(best, M, p):
            load[i] += 1
    # x with x + 1 + i == 0 mod p  iff  i == res[p]
    x, mod = 0, 1
    for p, r in res.items():
        want = (-(r + 1)) % p
        while x % p != want:
            x += mod
        mod *= p
    return x


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    rng = random.Random(seed)
    pr = primes_upto(400)
    fams = []
    for B in (13, 23, 43, 71, 113, 199, 397):
        fams.append([p for p in pr if p <= B])
    for a, b in ((2, 47), (2, 199), (4, 113), (4, 397), (6, 199), (10, 397)):
        fams.append([p for p in pr if a < p <= b])
    for m in (2, 3):
        worst = None
        n = neg = 0
        for P in fams:
            for M in (60, 210, 500, 1200, 2310, 5000, 12000, 30030):
                for mult in (False, True):
                    left = side(omegas(0, M, P, mult), 2 * m)
                    xs = [crt_window(M, P[:40], rng, mode) for mode in ("rand", "centre", "spread")]
                    xs.append(greedy_x(M, P[:60], m, rng))
                    for x in xs:
                        right = side(omegas(x, M, P, mult), m)
                        n += 1
                        d = right - left
                        if d < 0:
                            neg += 1
                            print("  NEGATIVE m=%d M=%d P=%d..%d (%d) mult=%s x=%d: %d < %d" % (m, M, P[0], P[-1], len(P), mult, x, right, left))
                        rel = d / max(1, left)
                        if left > 0 and (worst is None or rel < worst[0]):
                            worst = (round(rel, 3), M, P[0], P[-1], len(P), mult, right, left)
        print("weight 1/%d: %d windows, negative difference in %d; smallest (right-left)/left with left>0: %s" % (m, n, neg, worst))


if __name__ == "__main__":
    main()
