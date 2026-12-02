"""Theorem D's Jacobsthal bound for larger k, located by bisection.

bound(L) = z0(L; Q) - k - Lambda(L; Q), Q = first k primes. Any L with bound(L) >= 1 is a valid
upper bound for j(p_k#). bound is not proved monotone, so bisection only *locates* a crossing;
the L reported is checked directly (bound >= 1 there), so it is a valid bound regardless.
Also prints Lambda/pi(L) and the split of Lambda by the size of the smaller prime q of the
top-level pair, at the reported L.

  python jacobsthal_big.py k1,k2,...
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from hinge08 import Inst  # noqa: E402
from hinge01 import primes_upto  # noqa: E402


def run(k, allp):
    Q = [int(t) for t in allp[:k]]
    x = Q[-1]
    LMAX = int(1.6 * k * k * math.log(k)) + 10 * x
    inst = Inst(LMAX, Q)
    hit = np.zeros(LMAX + 1, dtype=np.int8)
    for q in Q:
        hit[q::q] = 1
    hit[0] = 1
    z0c = np.cumsum(1 - hit)  # z0c[L] = #{1 <= u <= L free of Q}
    isp = np.ones(LMAX + 1, dtype=np.int8)
    isp[:2] = 0
    for i in range(2, int(LMAX ** 0.5) + 1):
        if isp[i]:
            isp[i * i :: i] = 0
    pic = np.cumsum(isp)

    def bound(L):
        return int(z0c[L]) - k - inst.lam(L, k)

    lo = 2 * k
    hi = lo
    while hi <= LMAX and bound(hi) < 1:
        lo = hi
        hi = int(hi * 1.5)
    if hi > LMAX:
        return x, None
    while hi - lo > max(1, hi // 1000):
        mid = (lo + hi) // 2
        if bound(mid) >= 1:
            hi = mid
        else:
            lo = mid
    L = hi
    assert bound(L) >= 1
    lam = inst.lam(L, k)
    # split Lambda by the smaller prime of the top-level pair
    parts = {}
    P = inst.P
    for a in range(k - 1):
        q = P[a]
        if q * P[a + 1] > L:
            break
        tot = 0
        for b in range(a + 1, k):
            L2 = L // (q * P[b])
            if L2 == 0:
                break
            z = inst.cum0[a][L2]
            t = 0 if a == 0 else a + inst.lam(L2, a)
            tot += t if t < z else z
        e = round(math.log(q) / math.log(x), 1)
        parts[e] = parts.get(e, 0) + tot
    return x, (L, lam, int(pic[L]), parts)


def main():
    ks = [int(t) for t in sys.argv[1].split(",")]
    sys.setrecursionlimit(1000000)
    allp = primes_upto(2 * 10 ** 6)
    for k in ks:
        x, r = run(k, allp)
        if r is None:
            print("k=%d x=%d: no crossing found" % (k, x), flush=True)
            continue
        L, lam, piL, parts = r
        print("k=%5d x=%6d L=%10d  L/(k^2 log k)=%.3f  L/x^2=%.4f  log L/log x=%.3f  Lambda/pi(L)=%.3f" % (
            k, x, L, L / (k * k * math.log(k)), L / x ** 2, math.log(L) / math.log(x), lam / piL), flush=True)
        print("    Lambda by log(q)/log(x): " + ", ".join("%.1f:%.3f" % (e, v / piL) for e, v in sorted(parts.items())), flush=True)


if __name__ == "__main__":
    main()
