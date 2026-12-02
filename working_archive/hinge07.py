"""Checks for Theorem C (Section 9.6): the two hypotheses and the two ways of distributing the triple terms.

For q < p in P:  L = floor(M/(q p)),  n_q = #{r in P : r < q}.
  s1(q,p) = sum over k <= M with smallest P-prime q and p | k of (omega(k) - 2)            ("smallest prime")
  s2(q,p) = sum over k <= M with q p | k and omega(k) >= 3 of 2 (omega(k) - 2) / omega(k)    ("equal shares")
Both distribute the same total  sum_k (omega(k)-1)(omega(k)-2)  over the pairs.

Hypothesis (a):  sum_{p in P, p != min P} 1/p <= 1.
   claim: every pair with L >= q has  L - n_q - s1(q,p) > 0;  every pair with 1 <= L < q has s1 = 0.
Hypothesis (b):  (2/3)(lambda - 1/q) + n_q/q <= 1 for every q in P   (lambda = sum_{p in P} 1/p).
   claim: every pair with L >= q has  L - n_q - s2(q,p) >= 0;  every pair with 1 <= L < q has  L - d(q,p) - s2(q,p) >= 0,
   where d(q,p) = z0(L; P_{<q}) - z2(L; P_{<q}).
Also checked for all sets:  s2(q,p) <= (2/3) sum_{r in P, r != q,p} floor(L/r),  and the bad-pair inequality for s2
(the proof says it holds for every set), and that the totals of s1 and s2 agree.

usage: python hinge07.py [rounds] [seed]
"""
import sys, random
from fractions import Fraction
from hinge01 import primes_upto


def check(M, P):
    P = sorted(P)
    s = len(P)
    om = bytearray(M + 1)
    for p in P:
        for u in range(p, M + 1, p):
            om[u] += 1
    s1, s2 = {}, {}
    for k in range(2, M + 1):
        t = om[k]
        if t >= 3:
            pr = [p for p in P if k % p == 0]
            for a in range(t):
                for b in range(a + 1, t):
                    key = (pr[a], pr[b])
                    s2[key] = s2.get(key, 0) + Fraction(2 * (t - 2), t)
            for p in pr[1:]:
                key = (pr[0], p)
                s1[key] = s1.get(key, 0) + (t - 2)
    tot1 = sum(s1.values())
    tot2 = sum(s2.values())
    lam = sum(Fraction(1, p) for p in P)
    hyp_a = lam - Fraction(1, P[0]) <= 1
    hyp_b = all(Fraction(2, 3) * (lam - Fraction(1, q)) + Fraction(i, q) <= 1 for i, q in enumerate(P))
    res = dict(tot=(tot1 == tot2), hyp_a=hyp_a, hyp_b=hyp_b, a_fail=0, b_fail=0, s2bound_fail=0, bad_s2_fail=0, pairs=0)
    Lmax = M // (P[0] * P[1]) if s >= 2 else 0
    pref = bytearray(Lmax + 1)
    for i, q in enumerate(P):
        Lq = M // (q * P[i + 1]) if i + 1 < s else 0
        if Lq >= 1:
            c0 = [0] * (Lq + 1)
            c2 = [0] * (Lq + 1)
            a = b = 0
            for u in range(1, Lq + 1):
                v = pref[u]
                if v == 0:
                    a += 1
                elif v >= 2:
                    b += 1
                c0[u] = a
                c2[u] = b
            for j in range(i + 1, s):
                p = P[j]
                L = M // (q * p)
                if L == 0:
                    break
                res["pairs"] += 1
                v1 = s1.get((q, p), 0)
                v2 = s2.get((q, p), 0)
                ub = Fraction(2, 3) * sum(L // r for r in P if r != q and r != p and r <= L)
                if v2 > ub:
                    res["s2bound_fail"] += 1
                if L >= q:
                    if hyp_a and not (L - i - v1 > 0):
                        res["a_fail"] += 1
                    if hyp_b and not (L - i - v2 >= 0):
                        res["b_fail"] += 1
                else:
                    d = c0[L] - c2[L]
                    if v1 != 0 and hyp_a:
                        res["a_fail"] += 1
                    if L - d - v2 < 0:
                        res["bad_s2_fail"] += 1
        for u in range(q, Lmax + 1, q):
            pref[u] += 1
    return res


def main():
    rounds = int(sys.argv[1]) if len(sys.argv) > 1 else 1500
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = random.Random(seed)
    pr = primes_upto(400)
    n = na = nb = 0
    agg = dict(tot=0, a_fail=0, b_fail=0, s2bound_fail=0, bad_s2_fail=0, pairs=0)
    for it in range(rounds):
        M = rng.randint(20, rng.choice([300, 3000, 30000]))
        style = rng.random()
        cand = [p for p in pr if p <= M]
        if style < 0.35:                      # greedy fill towards hypothesis (a): sum without the smallest prime <= 1
            rng.shuffle(cand)
            cand.sort(key=lambda p: p * rng.random())
            P, tail = [], Fraction(0)
            for p in cand:
                Q = sorted(P + [p])
                if sum(Fraction(1, r) for r in Q[1:]) <= 1:
                    P = Q
                if len(P) >= rng.choice([4, 8, 15, 40]):
                    break
        elif style < 0.7:                     # consecutive primes from a random start, as many as (b) allows
            a = rng.randrange(0, max(1, len(cand) - 3))
            P = []
            for p in cand[a:]:
                Q = P + [p]
                lam = sum(Fraction(1, r) for r in Q)
                if all(Fraction(2, 3) * (lam - Fraction(1, q)) + Fraction(i, q) <= 1 for i, q in enumerate(Q)):
                    P = Q
                else:
                    break
        else:
            k = rng.randint(2, min(len(cand), 25))
            P = sorted(rng.sample(cand, k))
        if len(P) < 2:
            continue
        r = check(M, P)
        n += 1
        na += r["hyp_a"]
        nb += r["hyp_b"]
        agg["tot"] += (not r["tot"])
        for key in ("a_fail", "b_fail", "s2bound_fail", "bad_s2_fail", "pairs"):
            agg[key] += r[key]
    print("%d instances (%d satisfy (a), %d satisfy (b)), %d pairs with L >= 1" % (n, na, nb, agg["pairs"]))
    print("  totals of the two distributions differ: %d" % agg["tot"])
    print("  failures under (a): %d ; failures under (b): %d" % (agg["a_fail"], agg["b_fail"]))
    print("  s2 <= (2/3) sum floor(L/r) violated: %d ; bad-pair inequality for s2 violated: %d" % (agg["s2bound_fail"], agg["bad_s2_fail"]))


if __name__ == "__main__":
    main()
