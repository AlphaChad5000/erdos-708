# Referee 15, test 8: the measure representation of l(s,z) used in Propositions T and F, including endpoints.
#   l(s,z) = (s+z-1)^+ - (s-1)^+  =  measure{ theta in [1-z, 1) : theta < s }  = max(0, min(s,1) - (1-z))
# and its discrete form for multiples of 1/12:  l(s,z) = (1/12) #{ k integer : 12(1-z) <= k < 12, k < 12 s }
# (theta = k/12 represents the interval [k/12,(k+1)/12): for s a multiple of 1/12, theta < s there iff k/12 < s).
# Also: 0 <= l <= z, l non-decreasing in s, l(0,z) = 0, l(s,0) = 0, l(s,1) = min(s,1).
from fractions import Fraction as Fr
from common import ell
import random
bad = 0; n = 0
for zs in range(0, 13):
    z = Fr(zs, 12)
    prev = None
    for ss in range(0, 49):
        s = Fr(ss, 12)
        v = ell(s, z)
        meas = max(Fr(0), min(s, Fr(1)) - (1 - z))
        disc = Fr(sum(1 for k in range(12 - zs, 12) if k < ss), 12)
        n += 1
        if not (v == meas == disc and 0 <= v <= z and (prev is None or v >= prev)):
            bad += 1; print("BAD", s, z, v, meas, disc)
        prev = v
    assert ell(Fr(0), z) == 0 and ell(Fr(5, 7), Fr(0)) == 0
rng = random.Random(8)
for _ in range(200000):
    s = Fr(rng.randint(0, 4000), 1000); z = Fr(rng.randint(0, 1000), 1000)
    v = ell(s, z); meas = max(Fr(0), min(s, Fr(1)) - (1 - z)); n += 1
    if v != meas or not (0 <= v <= z):
        bad += 1
print("checks:", n, "failures:", bad)
