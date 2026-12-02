# Referee 15, test 9d: literal re-computation (memoised recursion + literal membership, as in t9 Part 1) of
# two further failures of the unclaimed inequality (star) reported by the table-based scan of t9:
#  (1) all primes below 127 heavy (0/1 weights), order by decreasing prime, L = 278 and 314;
#  (2) the same with strictly increasing weights (order forced): z_r = 0.5 + 0.01*index, theta = 0.4.
from fractions import Fraction as Fr
from common import primes_upto
import t9_star as S
p = 127
below = primes_upto(p - 1)
z = {r: Fr(1) for r in below}
for L in (277, 278, 314):
    lhs, rhs, N, src, det = S.star_literal(p, z, Fr(0), {r: -r for r in below}, L)
    print("p=127, all z=1, theta=0, decreasing prime, L=%d: lhs=%d rhs=%d N=%d sources=%d %s" % (L, lhs, rhs, N, src, "(star) FAILS" if lhs > rhs else "ok"))
    lhs, rhs, N, src, det = S.star_literal(p, z, Fr(0), {r: r for r in below}, L)
    print("p=127, all z=1, theta=0, increasing prime, L=%d: lhs=%d rhs=%d N=%d sources=%d %s" % (L, lhs, rhs, N, src, "(star) FAILS" if lhs > rhs else "ok"))
z2 = {r: Fr(50 + i, 100) for i, r in enumerate(below)}
for L in (278, 314):
    lhs, rhs, N, src, det = S.star_literal(p, z2, Fr(4, 10), {r: 0 for r in below}, L)
    print("p=127, z_r=0.50..0.%d increasing with r (all heavy, order forced), theta=0.4, L=%d: lhs=%d rhs=%d N=%d sources=%d %s"
          % (50 + len(below) - 1, L, lhs, rhs, N, src, "(star) FAILS" if lhs > rhs else "ok"))
