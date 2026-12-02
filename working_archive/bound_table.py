"""Explicit values of the bound  g(n) <= ceil(c*n + pi(Y-1)) - 1,
Y = Y_c(n) = least integer with Y - pi(Y-1) >= c*n   (Theorem R),
and comparison with the published bounds 12n (c = 97/10) and 11n (c = 56501/6400)."""
from fractions import Fraction as F
from math import ceil
import bisect
from lib708 import primes_upto

LIM = 3_000_000
PR = primes_upto(LIM)
def pi(x):
    return bisect.bisect_right(PR, x)

def Yc(c, n):
    # least integer Y with Y - pi(Y-1) >= c n   (Y - pi(Y-1) is nondecreasing in Y)
    target = c * n
    lo, hi = 1, int(2 * target) + 10
    while lo < hi:
        mid = (lo + hi) // 2
        if mid - pi(mid - 1) >= target:
            hi = mid
        else:
            lo = mid + 1
    assert lo < LIM
    return lo

def bound(c, n):
    Y = Yc(c, n)
    return ceil(c * n + pi(Y - 1)) - 1, Y

for c, old, name in [(F(97, 10), 12, "97/10 (kernel-verified hinge)"), (F(56501, 6400), 11, "56501/6400 (refereed hinge)"), (F(2), None, "2 (conjectured hinge)")]:
    print("threshold c =", name)
    last_bad = None
    if old:
        for n in range(1, 100001):
            b, Y = bound(c, n)
            if b >= old * n:
                last_bad = n
        print(f"   new bound < {old}n for every n with {last_bad+1} <= n <= 100000 (last failure n = {last_bad})")
    for n in [10, 100, 1000, 10**4, 10**5]:
        b, Y = bound(c, n)
        print(f"   n={n:>6}: Y={Y:>8}  bound={b:>8}  bound/n={b/n:.4f}")
