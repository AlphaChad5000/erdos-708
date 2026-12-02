"""hs_rec.py -- a two-sided, window-free recursion for (HS), one prime at a time (largest prime last).
Primes r_1 < ... < r_k below p.  m_k(n) = part of n made of the first k primes.
N(k, l, Y)  = #{u <= l : m_k(u) > Y}.
Dm(k, l, Y) >= max over windows K of length l of  N(k,l,Y) - #{c in K : m_k(c) > Y}      (largest possible loss)
Dp(k, l, Y) >= max over windows K of length l of  #{c in K : m_k(c) > Y} - N(k,l,Y)      (largest possible gain)
Recursion on the exponent a of q = r_k:  #{c in K : m_k(c) > Y} = sum_a [ G_a(Y_a) - G_{a+1}(Y_a) ],
G_a(Z) = #{c in K/q^a : m_{k-1}(c) > Z},  Y_a = floor(Y/q^a);  K/q^a has l_a or l_a + 1 elements, l_a = floor(l/q^a).
(HS) for p, L, X follows if Dm(k, L, X) <= A = #{p-smooth u in (X, L]}.
Usage: python hs_rec.py p"""
import sys, bisect
from functools import lru_cache
sys.setrecursionlimit(1000000)
p = int(sys.argv[1]) if len(sys.argv) > 1 else 19
PR = [q for q in range(2, p) if all(q % d for d in range(2, int(q ** .5) + 1))]
K = len(PR)
@lru_cache(maxsize=None)
def N(k, l, Y):
    if l <= 0: return 0
    if k == 0: return l if Y < 1 else 0
    if Y < 1: return l
    q = PR[k - 1]; s = 0; a = 0
    while l // q ** a >= 1:
        Ya = Y // q ** a
        s += N(k - 1, l // q ** a, Ya) - N(k - 1, l // q ** (a + 1), Ya)
        a += 1
    return s
@lru_cache(maxsize=None)
def Dm(k, l, Y):
    if l <= 0 or k == 0 or Y < 1: return 0           # Y < 1: every element counts, in any window
    q = PR[k - 1]; s = 0; a = 0
    while l // q ** a >= 1:
        Ya = Y // q ** a
        s += Dm(k - 1, l // q ** a, Ya) + Dp1(k - 1, l // q ** (a + 1), Ya)
        a += 1
    return min(N(k, l, Y), s)
@lru_cache(maxsize=None)
def Dp(k, l, Y):
    if k == 0 or Y < 1: return 0
    if l <= 0: return 0
    q = PR[k - 1]; s = 0; a = 0
    while l // q ** a >= 1:
        Ya = Y // q ** a
        s += (Dp(k - 1, l, Ya) if a == 0 else Dp1(k - 1, l // q ** a, Ya)) + Dm(k - 1, l // q ** (a + 1), Ya)
        a += 1
    return min(l - N(k, l, Y), s + 1)                 # + 1: the q-centre beyond the last level
def Dp1(k, l, Y):                                     # window of l or l + 1 elements, compared with [1, l]
    if Y < 1: return 1                                # all l+1 elements count against l
    if k == 0: return 0
    return min(l + 1 - N(k, l, Y), Dp(k, l, Y) + 1)
def smooth(lim):
    xs = [1]
    for r in PR:
        new = []
        for x in xs:
            y = x
            while y <= lim: new.append(y); y *= r
        xs = new
    return sorted(xs)
worst = None
for L in [10 ** e for e in range(2, 8)] + [3 * 10 ** e for e in range(2, 7)]:
    sm = smooth(L); row = None
    for c in (p, p + 4, 30, 50, 80, 120, 200, 300, 400, 600, 900, 1500, 3000, 10000):
        X = L // c
        if X < 1: continue
        A = len(sm) - bisect.bisect_right(sm, X)
        d = Dm(K, L, X)
        r = d / A if A else float("inf")
        if row is None or r > row[0]: row = (r, c, d, A, N(K, L, X))
    print("p=%d L=%.0e  worst over c: Dm/A = %.3f at L/X=%d  (Dm=%d, A=%d, N=%d)" % (p, L, row[0], row[1], row[2], row[3], row[4]), flush=True)
    N.cache_clear(); Dm.cache_clear(); Dp.cache_clear()
