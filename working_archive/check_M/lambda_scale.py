"""How Lambda(L; first k primes) grows at a fixed scale L = x^u, and the inner mechanism.

Part A: for each k and u, prints Lambda/pi(L) and (z0 - k)/pi(L). The bound of Theorem D
        holds at L exactly when Lambda < z0 - k. If Lambda/pi(L) rises with k at fixed u,
        the crossing exponent keeps moving up.
Part B: inner levels. For a prime q and y = q^v, compares Lambda(y; primes < q) with
        Phi(y, q) = z0(y; primes < q). Where Lambda(y; primes < q) + n_q >= Phi(y, q), the
        top-level term of a pair (q, p) with L/(qp) = y equals Phi(y, q) (the cap does not bind).

  python lambda_scale.py A k1,k2,... u1,u2,...
  python lambda_scale.py B q1,q2,... v1,v2,...
"""
from __future__ import annotations

import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from hinge08 import Inst  # noqa: E402
from hinge01 import primes_upto  # noqa: E402


def z0_count(L, Q):
    hit = bytearray(L + 1)
    for q in Q:
        hit[q::q] = b"\x01" * len(hit[q::q])
    return L - sum(hit[1:])


def pi_count(L, allp):
    import bisect
    return bisect.bisect_right(allp, L)


def main():
    sys.setrecursionlimit(1000000)
    mode = sys.argv[1]
    a = [int(t) if mode == "A" else int(t) for t in sys.argv[2].split(",")]
    b = [float(t) for t in sys.argv[3].split(",")]
    allp = [int(t) for t in primes_upto(3 * 10 ** 7)]
    if mode == "A":
        for k in a:
            Q = allp[:k]
            x = Q[-1]
            for u in b:
                L = int(x ** u)
                if L > 2.5 * 10 ** 7:
                    continue
                inst = Inst(L, Q)
                lam = inst.lam(L, k)
                piL = pi_count(L, allp)
                z0 = z0_count(L, Q)
                print("k=%5d x=%6d u=%.2f L=%9d  Lambda/pi=%.3f  (z0-k)/pi=%.3f  %s" % (
                    k, x, u, L, lam / piL, (z0 - k) / piL, "holds" if z0 - k - lam >= 1 else "fails"), flush=True)
    else:
        for q in a:
            Q = [p for p in allp if p < q]
            nq = len(Q)
            for v in b:
                y = int(q ** v)
                if y > 2.5 * 10 ** 7:
                    continue
                inst = Inst(y, Q)
                lam = inst.lam(y, nq)
                phi = z0_count(y, Q)
                print("q=%5d v=%.2f y=%9d  Phi=%8d  n_q+Lambda=%9d  ratio=%.3f  -> term is %s" % (
                    q, v, y, phi, nq + lam, (nq + lam) / phi, "Phi" if nq + lam >= phi else "the cap"), flush=True)


if __name__ == "__main__":
    main()
