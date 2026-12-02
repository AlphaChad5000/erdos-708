"""Checks of Section 9.9: Statement (M) implies (H_2) for every weight in [0, 1],
with multiplicity.

Weights are z_q = c_q / D with integers 0 <= c_q <= D, so everything is exact in
integers after multiplying by D. Notation (all scaled by D):
  W(n)      = sum_q c_q v_q(n)                 (primes q <= M only; others weight 0)
  Wlt(n, p) = sum_{q < p} c_q v_q(n)
  clamp(y, 0, c) = min(max(y, 0), c)

For a prime p and j >= 1 with p^j <= M put L = M // p^j and a = D - j c_p.
  A_full(p, j) = sum over c in I/p^j (all of it)       of clamp(Wlt(c) - a, 0, c_p)
  A(p, j)      = the same over the first L elements of I/p^j (the window J)
  A0(p, j)     = the same over c = 1..L
  B(p, j)      = the same over u = 1..L with P+(u) >= p (the sources of (M))
  A2(p, j)     = over d = 1..L of clamp(Wlt(d) - (2D - j c_p), 0, c_p)

Checked:
  I1  sum A_full  = sum_{b in I} (W(b) - D)^+                     (Steps 1-2, window)
  I2  sum A0      = sum_{k <= M} (W(k) - D)^+                     (same, window [1, M])
  I3  sum (A0 - B) = sum_{k=2}^{M} min(c_{P+(k)}, (W(k) - D)^+)    (Step 5, the bijection)
  I4  sum A2      = sum_{k <= M} (W(k) - 2D)^+                    (Steps 1-2, threshold 2)
  D1  A >= B for every (p, j)                                     (what (M) gives)
  M1  (M) itself: no shortfall in the matching for (p, L, J)
  F   RHS - LHS >= sum_k [min(D, (W-D)^+) - min(c_{P+(k)}, (W-D)^+)] >= 0
Positive control (PC): the matching with the p-smooth u >= 2 added as sources must
fail in some windows, so the matcher can see a failure.

  python check_M.py rand MMAX N SEED [nomatch]
"""
from __future__ import annotations

import random
import sys
from math import gcd

import os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import hinge19  # noqa: E402


def primes_upto(n):
    return hinge19.primes_upto(n)


def factor_small(n, primes):
    """Exponents of the primes in `primes` dividing n (n > 0), and the cofactor."""
    f = []
    for q in primes:
        if n % q == 0:
            e = 0
            while n % q == 0:
                n //= q
                e += 1
            f.append((q, e))
    return f, n


def clamp(y, c):
    if y <= 0:
        return 0
    return c if y > c else y


def make_weights(primes, D, rng):
    kind = rng.randrange(6)
    c = {}
    for q in primes:
        if kind == 0:
            c[q] = D  # 0/1 case
        elif kind == 1:
            c[q] = rng.randrange(D + 1)
        elif kind == 2:
            c[q] = rng.choice([0, 0, D, rng.randrange(D + 1)])
        elif kind == 3:
            c[q] = D if q >= 5 else rng.randrange(D + 1)
        elif kind == 4:
            c[q] = rng.randrange(D // 2, D + 1)
        else:
            c[q] = rng.randrange(1, D + 1)
    return c, kind


def lcm_upto(k):
    l = 1
    for a in range(2, k + 1):
        l = l * a // gcd(l, a)
    return l


def make_x(M, rng):
    kind = rng.randrange(5)
    if kind == 0:
        return rng.randrange(0, 3000)
    if kind == 1:
        return rng.randrange(0, 10 ** 15)
    if kind == 2:
        K = rng.randrange(2, 31)
        return rng.randrange(1, 40) * lcm_upto(K) - rng.randrange(0, M + 1)
    if kind == 3:
        K = rng.randrange(2, 31)
        return max(0, rng.randrange(1, 40) * lcm_upto(K) - rng.randrange(0, M + 1) // 2 - M // 2)
    return 0


_inst_cache = {}


def m_instance(L, p, allp, with_smooth=False):
    key = (L, p, with_smooth)
    if key not in _inst_cache:
        small = [q for q in allp if q < p]
        cnt = {}
        for u in range(2, L + 1):
            m, rest = hinge19.smooth_part(u, small)
            if rest > 1 or with_smooth:
                cnt[m] = cnt.get(m, 0) + 1
        ms = sorted(cnt, reverse=True)
        _inst_cache[key] = (ms, [cnt[m] for m in ms])
    return _inst_cache[key]


def one(M, D, rng, do_match, stats):
    primes = primes_upto(M)
    c, wkind = make_weights(primes, D, rng)
    x = make_x(M, rng)

    def Wlt(n_f, p):
        return sum(c[q] * e for q, e in n_f if q < p)

    def W(n_f):
        return sum(c[q] * e for q, e in n_f)

    # factorisations of 1..M
    fk = [None] + [factor_small(k, primes)[0] for k in range(1, M + 1)]

    RHS = 0
    for b in range(x + 1, x + M + 1):
        RHS += max(W(factor_small(b, primes)[0]) - D, 0)
    LHS = sum(max(W(fk[k]) - 2 * D, 0) for k in range(1, M + 1))
    S1 = sum(max(W(fk[k]) - D, 0) for k in range(1, M + 1))
    loss_k = 0
    bound = 0
    for k in range(2, M + 1):
        pk = fk[k][-1][0]
        y = max(W(fk[k]) - D, 0)
        loss_k += min(c[pk], y)
        bound += min(D, y) - min(c[pk], y)

    sA_full = sA0 = sB = sA2 = 0
    for p in primes:
        pj = p
        j = 1
        while pj <= x + M:  # powers above M can still divide window elements (L = 0 there)
            L = M // pj
            a = D - j * c[p]
            a2 = 2 * D - j * c[p]
            first = (x // pj + 1) * pj
            s = first // pj
            last = (x + M) // pj
            Afull = A = 0
            for idx, cc in enumerate(range(s, last + 1)):
                t = clamp(Wlt(factor_small(cc, primes)[0], p) - a, c[p])
                Afull += t
                if idx < L:
                    A += t
            A0 = B = A2 = 0
            for u in range(1, L + 1):
                wl = Wlt(fk[u], p)
                t = clamp(wl - a, c[p])
                A0 += t
                A2 += clamp(wl - a2, c[p])
                if u > 1 and fk[u][-1][0] >= p:
                    B += t
            sA_full += Afull
            sA0 += A0
            sB += B
            sA2 += A2
            stats["pj" if pj <= M else "pj_high"] += 1
            if A < B:
                stats["D1_fail"] += 1
                print("D1 FAIL M=%d D=%d x=%d p=%d j=%d A=%d B=%d c=%s" % (M, D, x, p, j, A, B, c), flush=True)
            if do_match and 3 <= p <= L:
                ms, cs = m_instance(L, p, primes)
                if ms and ms != [1]:
                    stats["M1"] += 1
                    if hinge19.deficiency(L, s - 1, ms, cs):
                        stats["M1_fail"] += 1
                        print("M1 FAIL L=%d p=%d x=%d" % (L, p, s - 1), flush=True)
            if do_match and p >= 3 and L >= 2:
                msS, csS = m_instance(L, p, primes, True)
                stats["PC"] += 1
                if hinge19.deficiency(L, s - 1, msS, csS):
                    stats["PC_fail"] += 1
            pj *= p
            j += 1

    ok = True
    for name, lhs, rhs in (("I1", sA_full, RHS), ("I2", sA0, S1), ("I3", sA0 - sB, loss_k), ("I4", sA2, LHS)):
        if lhs != rhs:
            ok = False
            stats[name + "_fail"] += 1
            print("%s FAIL M=%d D=%d x=%d: %d vs %d" % (name, M, D, x, lhs, rhs), flush=True)
    if bound < 0:
        stats["bound_neg"] += 1
        print("bound negative?! M=%d" % M, flush=True)
    if RHS - LHS < bound:
        stats["F_fail"] += 1
        print("F FAIL M=%d D=%d x=%d: RHS-LHS=%d bound=%d" % (M, D, x, RHS - LHS, bound), flush=True)
    if RHS - LHS == bound:
        stats["F_tight"] += 1
    stats["inst"] += 1
    stats["wkind%d" % wkind] += 1
    return ok


def main():
    from collections import Counter

    mode = sys.argv[1]
    assert mode == "rand"
    MMAX = int(sys.argv[2])
    N = int(sys.argv[3])
    seed = int(sys.argv[4])
    do_match = not (len(sys.argv) > 5 and sys.argv[5] == "nomatch")
    rng = random.Random(seed)
    stats = Counter()
    # Known failure for the matcher: L = 3, p = 5, window {5, 6, 7}, smooth sources 2, 3
    # both need the single host 6.
    msS, csS = m_instance(3, 5, primes_upto(5), True)
    assert hinge19.deficiency(3, 4, msS, csS) == 1, "matcher does not see a known failure"
    _inst_cache.clear()
    for i in range(N):
        M = rng.randrange(2, MMAX + 1)
        D = rng.choice([1, 2, 3, 4, 5, 6, 7, 10, 12, 30, 60])
        one(M, D, rng, do_match, stats)
        if (i + 1) % 1000 == 0:
            print("progress %d: %s" % (i + 1, dict(stats)), flush=True)
    print("done MMAX=%d N=%d seed=%d match=%s" % (MMAX, N, seed, do_match))
    for k in sorted(stats):
        print("  %s = %d" % (k, stats[k]))


if __name__ == "__main__":
    sys.setrecursionlimit(100000)
    main()
