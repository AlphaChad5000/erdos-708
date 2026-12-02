# Referee 6: Lemma P, (O1), (O2), the table e(p, p~), and small numeric facts, by brute force.
import sys, time
from math import gcd, ceil
from fractions import Fraction

t0 = time.time()

# ---------- Lemma P: brute force over all d<d', all M, all x mod lcm ----------
def count_mult(d, x, M):          # multiples of d in (x, x+M]
    return (x + M) // d - x // d

def lemmaP(DMAX):
    best = None
    arg = None
    ncases = 0
    for d in range(1, DMAX + 1):
        for d2 in range(d + 1, DMAX + 1):
            l = d * d2 // gcd(d, d2)
            # need >= 13 multiples of d2: M >= 12*d2+1 ; beyond M = 14*d2 the count only grows; scan a generous range
            for M in range(12 * d2 + 1, 15 * d2 + 2):
                for x in range(l):
                    a = count_mult(d, x, M)
                    b = count_mult(d2, x, M)
                    if a >= 13 and b >= 13:
                        ncases += 1
                        u = a + b - count_mult(l, x, M)
                        if best is None or u < best:
                            best, arg = u, (d, d2, M, x, a, b)
    return best, arg, ncases

best, arg, n = lemmaP(26)
print("Lemma P brute force, d<d'<=26, M in [12d'+1, 15d'+1], all x mod lcm: min union =", best, "at", arg, "cases:", n)

# monotonicity in M beyond the scanned range: the union size for fixed x is non-decreasing in M, so
# larger M cannot give a smaller union with both counts >= 13 unless reached with smaller M at the same x. OK.

# the table in the proof: for each coprime u>v>=1 the bound 13 + g(max(13, floor(12u/v)))
def g(N, u):
    return N - ceil(Fraction(N, u))
worst = 99
for u in range(2, 400):
    for v in range(1, u):
        if gcd(u, v) != 1:
            continue
        N = max(13, (12 * u) // v)
        worst = min(worst, 13 + g(N, u))
        if u <= 6:
            pass
print("Lemma P table: min over coprime u>v of 13+g(max(13,floor(12u/v))) =", worst)
for u in range(2, 8):
    vals = []
    for v in range(1, u):
        if gcd(u, v) == 1:
            N = max(13, (12 * u) // v)
            vals.append((v, N, g(N, u)))
    print("   u=%d: (v, Nmin, g) = %s" % (u, vals))

# ---------- (O1), (O2) ----------
def odd_count(start_odd, length, primes):
    return sum(1 for i in range(length) if any((start_odd + 2 * i) % p == 0 for p in primes))
o1 = min(odd_count(a, 17, (3, 5)) for a in range(1, 2 * 15 + 2, 2))
o2 = min(odd_count(a, 19, (5, 7)) for a in range(1, 2 * 35 + 2, 2))
print("(O1) min over all starts of #{div by 3 or 5} among 17 consecutive odd:", o1)
print("(O2) min over all starts of #{div by 5 or 7} among 19 consecutive odd:", o2)
# sharpness of lengths
print("   with 16 odd / (3,5):", min(odd_count(a, 16, (3, 5)) for a in range(1, 32, 2)),
      "; with 18 odd / (5,7):", min(odd_count(a, 18, (5, 7)) for a in range(1, 72, 2)))

# ---------- e(p, p~) table of (5c) ----------
def e(p, pt, qs):
    n = (p * qs) // pt
    return n, -(-n // p), n - (-(-n // p))
print("e(p,p~) for q*=17:", {(p, pt): e(p, pt, 17) for (p, pt) in [(7, 11), (5, 7), (3, 5), (3, 7)]})
print("e(p,p~) for q*=19:", {(p, pt): e(p, pt, 19) for (p, pt) in [(5, 7), (5, 11), (5, 13), (3, 5), (3, 7), (2, 3)]})
# true minimum of |A(pt*delta/p) \ L| over all windows with M >= q* delta (scale delta/p = 1: delta = p, d = pt)
def true_min_E(p, pt, qs, Ncap):
    # window (x, x+M]; multiples of pt not multiples of p; subject to M >= qs*p and #multiples of p (=delta) <= Ncap
    best = None
    for M in range(qs * p, (Ncap + 1) * p + 1):
        for x in range(p * pt):
            if count_mult(p, x, M) > Ncap:
                continue
            val = count_mult(pt, x, M) - count_mult(p * pt, x, M)
            if best is None or val < best:
                best = val
    return best
print("true minima of #(A(p~ delta/p) minus L) [delta/p scaled to 1], N<=22:")
for qs, pairs in ((17, [(7, 11), (5, 7), (3, 5), (3, 7)]), (19, [(5, 7), (5, 11), (5, 13), (3, 5), (3, 7), (2, 3)])):
    for (p, pt) in pairs:
        print("   q*=%d (p,p~)=(%d,%d): claimed e=%d, true min=%s" % (qs, p, pt, e(p, pt, qs)[2], true_min_E(p, pt, qs, 22)))

# ---------- Step 6 numbers ----------
print("floor(7*13/11)=", 7 * 13 // 11, " floor(11*13/13)=", 11, " 143/7 =", 143 / 7)
print("powers of two in (M/6, M] max count:", max(sum(1 for a in range(0, 40) if M / 6 < 2 ** a <= M) for M in range(2, 100000)))
print("time", round(time.time() - t0, 1))
