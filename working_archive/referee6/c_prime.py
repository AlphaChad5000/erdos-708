# Referee 6: independent check of Counting fact C'
# s_i(L) = #{2<=n<=L : all prime factors in R_i},  m_i(L) = min # coprime to Q_i among L consecutive ints
import sys, bisect, time
from math import gcd
from fractions import Fraction

P = [2, 3, 5, 7, 11, 13]
Q = [1, 2, 6, 30, 210, 2310, 30030]
t0 = time.time()

def m_table(Qi):
    """m(L) for 0 <= L <= Qi (one full period), brute force over all starts mod Qi."""
    ind = [1 if gcd(r, Qi) == 1 else 0 for r in range(Qi)]
    pref = [0]
    for r in range(2 * Qi + 1):
        pref.append(pref[-1] + ind[r % Qi])
    tab = []
    for L in range(Qi + 1):
        tab.append(min(pref[s + L] - pref[s] for s in range(Qi)))
    return tab

def phi(Qi):
    return sum(1 for r in range(Qi) if gcd(r, Qi) == 1)

MT = {}
PH = {}
for i in range(6):
    MT[i] = m_table(Q[i])
    PH[i] = phi(Q[i])
    # sanity: non-decreasing, m(Q)=phi
    assert all(MT[i][L] <= MT[i][L + 1] for L in range(Q[i])), i
    assert MT[i][Q[i]] == PH[i]
print("m tables done", round(time.time() - t0, 1), "s; phi:", PH)

def m(i, L):
    q, r = divmod(L, Q[i])
    return PH[i] * q + MT[i][r]

# independent brute-force cross-check of the periodic-additive formula for small L (direct windows)
for i in range(1, 5):
    Qi = Q[i]
    for L in list(range(0, 80)) + [Qi - 1, Qi, Qi + 1, 2 * Qi + 13, 3 * Qi + 14]:
        best = min(sum(1 for b in range(s, s + L) if gcd(b, Qi) == 1) for s in range(Qi))
        assert best == m(i, L), (i, L, best, m(i, L))
print("periodic-additive formula cross-checked by direct window enumeration (levels 1..4)")

def smooth(primes, B):
    out = [1]
    for p in primes:
        new = []
        for v in out:
            w = v
            while w <= B:
                new.append(w)
                w *= p
        out = new
    out.sort()
    return out

for BOUND_EXP in (40, 64):
    B = 2 ** BOUND_EXP
    print("=== smooth L up to 2^%d ===" % BOUND_EXP)
    for i in range(6):
        sm = smooth(P[i:], B)          # includes 1
        fails = []
        eq = []
        for idx, L in enumerate(sm):
            s = idx                    # number of smooth n in [2, L]
            mm = m(i, L)
            if s > mm:
                fails.append((L, s, mm))
            elif s == mm and L > 1:
                eq.append(L)
        print("level %d: #smooth in [2,2^%d] = %d ; failures (L,s,m): %s ; equality at L in %s"
              % (i, BOUND_EXP, len(sm) - 1, fails, eq[:20]))

# every integer L up to 10^6, all levels
LIM = 10 ** 6
for i in range(6):
    sm = smooth(P[i:], LIM)
    fails = []
    j = 0
    for L in range(1, LIM + 1):
        while j + 1 < len(sm) and sm[j + 1] <= L:
            j += 1
        s = j
        if s > m(i, L):
            fails.append((L, s, m(i, L)))
    print("every L<=10^6, level %d: failures %s" % (i, fails))

print("values at 13: s =", [bisect.bisect_right(smooth(P[i:], 13), 13) - 1 for i in range(6)],
      " m =", [m(i, 13) for i in range(6)])
print("values at 14: s =", [bisect.bisect_right(smooth(P[i:], 14), 14) - 1 for i in range(6)],
      " m =", [m(i, 14) for i in range(6)])

# tail inequalities
print("41^6 =", 41 ** 6, " 2^40/5 =", Fraction(2 ** 40, 5), " ok:", 41 ** 6 * 5 < 2 ** 40)
print("(42/41)^6 < 2:", Fraction(42, 41) ** 6 < 2)
print("phi(Q)/Q:", [str(Fraction(PH[i], Q[i])) for i in range(6)], " min >= 16/77:",
      min(Fraction(PH[i], Q[i]) for i in range(6)) >= Fraction(16, 77))
Lstar = Fraction(480) / (Fraction(16, 77) - Fraction(1, 5))
print("(16/77)L - 480 >= L/5 iff L >=", Lstar)
# strict induction check (1+t)^6 <= 2^t/5 for t=40..2000
assert all(5 * (1 + t) ** 6 <= 2 ** t for t in range(40, 2000))
# Jacobsthal-type facts used elsewhere
print("m_4(10) [any 10 consecutive contain one coprime to 210]:", m(4, 10), " m_4(9):", m(4, 9))
print("m_3(13), m_4(13), m_5(13), m_5(14):", m(3, 13), m(4, 13), m(5, 13), m(5, 14))
print("total time", round(time.time() - t0, 1))
