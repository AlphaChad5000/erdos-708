"""Growth of the Jacobsthal bound from Theorem D for Q = the primes up to x.

For each k, evaluates  z0(L; Q) - k - Lambda(L; Q)  on a geometric grid of L (ratio 1.02)
and reports the first grid point where it is >= 1. That L is a valid upper bound for
j(p_k#) (not necessarily the least one the theorem gives). Printed against x^2, x^2/log x
and k^2 log k to see the growth.

  python jacobsthal_scale.py k1,k2,...
"""
from __future__ import annotations

import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from hinge08 import Inst  # noqa: E402
from hinge01 import primes_upto  # noqa: E402


def main():
    ks = [int(t) for t in sys.argv[1].split(",")]
    sys.setrecursionlimit(1000000)
    allp = primes_upto(10 ** 6)
    print("k     x      L_bound     L/x^2   L*log(x)/x^2   L/(k^2 log k)")
    for k in ks:
        Q = list(allp[:k])
        x = Q[-1]
        LMAX = 4 * x * x
        inst = Inst(LMAX, Q)
        hit = bytearray(LMAX + 1)
        for q in Q:
            hit[q::q] = b"\x01" * len(hit[q::q])
        # cumulative z0 at grid points only
        grid = []
        L = float(allp[k])
        while L <= LMAX:
            grid.append(int(L))
            L *= 1.02
        grid = sorted(set(grid))
        found = None
        z0 = 0
        gi = 0
        for n in range(1, LMAX + 1):
            if not hit[n]:
                z0 += 1
            if gi < len(grid) and n == grid[gi]:
                gi += 1
                if z0 - k >= 1:
                    lam = inst.lam(n, k)
                    if z0 - k - lam >= 1:
                        found = (n, z0, lam)
                        break
            if gi >= len(grid):
                break
        if found is None:
            print("%4d %6d   none up to 4x^2" % (k, x), flush=True)
            continue
        Lb = found[0]
        print("%4d %6d %11d   %6.3f   %8.3f      %6.3f" % (
            k, x, Lb, Lb / x ** 2, Lb * math.log(x) / x ** 2, Lb / (k * k * math.log(k))), flush=True)


if __name__ == "__main__":
    main()
