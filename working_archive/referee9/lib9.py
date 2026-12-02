# Referee helper library (written from scratch for the review of Part B).
import numpy as np
from math import prod, lcm


def primes_upto(n):
    if n < 2:
        return []
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return [int(i) for i in np.nonzero(s)[0]]


def omega_arr(P, n, dtype=np.int16):
    """w[m] = number of primes of P dividing m (0 <= m <= n); w[0] := 0."""
    w = np.zeros(n + 1, dtype=dtype)
    for p in P:
        if p <= n:
            w[p::p] += 1
    w[0] = 0
    return w


# ---------------- definition-level (slow, pure Python big ints) -------------
def om(m, P):
    return sum(1 for p in P if m % p == 0)


def delta_def(x, M, P):
    a = sum(max(om(b, P) - 1, 0) for b in range(x + 1, x + M + 1))
    c = sum(max(om(k, P) - 2, 0) for k in range(1, M + 1))
    return a - c


def z_def(L, R):
    z = [0, 0, 0]
    for u in range(1, L + 1):
        z[min(om(u, R), 2)] += 1
    return tuple(z)


def Z_def(J, R):
    return sum(1 for j in J if om(j, R) == 0)


def pc(mask):
    """prefix counts: out[L] = #{1<=u<=L : mask[u]} ; mask indexed 0..n"""
    out = np.zeros(len(mask), dtype=np.int64)
    if len(mask) > 1:
        out[1:] = np.cumsum(mask[1:])
    return out


# ---------------- terms of Proposition 9.10 for all M <= Mmax ---------------
def terms(P, Mmax, want_arrays=True):
    """For the standard split G = {L_qp >= q}, G' = {1 <= L_qp < q}.
    Returns dict with
      Bstd[M], Bopt[M] : bound of Prop 9.10 (standard G / best G) for every M
      z0[M], z2[M]
      min term (case-(a) s) and (case-(b) s, scaled by D) and where
      checks: totals of s equal sum (t-1)(t-2) for every M
    All s are computed from the definitions in the proof of Theorem C.
    """
    P = sorted(p for p in P if p <= Mmax)
    w = omega_arr(P, Mmax)
    minp = np.zeros(Mmax + 1, dtype=np.int64)
    for p in reversed(P):
        minp[p::p] = p
    tmax = int(w.max()) if len(w) else 0
    D = 1
    for t in range(3, max(tmax, 3) + 1):
        D = lcm(D, t)
    w64 = w.astype(np.int64)
    target = np.cumsum(np.where(w64 >= 1, (w64 - 1) * (w64 - 2), 0))
    d_std = np.zeros(Mmax + 2, dtype=np.int64)
    d_opt = np.zeros(Mmax + 2, dtype=np.int64)
    d_sa = np.zeros(Mmax + 2, dtype=np.int64)
    d_sb = np.zeros(Mmax + 2, dtype=np.int64)
    d_ta = np.zeros(Mmax + 2, dtype=np.int64)   # sum of case-(a) terms
    res = dict(D=D)
    min_a_G = None; min_a_Gp = None; min_b_G = None; min_b_Gp = None
    first_neg_a = None; first_neg_b = None   # smallest M=q*p*L with a negative term
    for i, q in enumerate(P):
        if i + 1 >= len(P) or q * P[i + 1] > Mmax:
            break
        Q = P[:i]
        Lq = Mmax // (q * P[i + 1])
        wq = omega_arr(Q, Lq)
        c0 = pc(wq == 0)
        c1 = pc(wq == 1)
        for p in P[i + 1:]:
            d = q * p
            Lmax = Mmax // d
            if Lmax == 0:
                break
            L = np.arange(1, Lmax + 1, dtype=np.int64)
            ks = d * L
            t = w64[ks]
            sa_inc = np.where(minp[ks] == q, t - 2, 0)
            sb_inc = np.where(t >= 3, 2 * (t - 2) * (D // np.maximum(t, 1)), 0)
            sa = np.cumsum(sa_inc)
            sb = np.cumsum(sb_inc)
            z0 = c0[1:Lmax + 1]
            z1 = c1[1:Lmax + 1]
            z2 = L - z0 - z1
            dd = z0 - z2
            inG = L >= q
            base = np.where(inG, L - i, L - dd)
            ta = base - sa
            tb = D * base - sb
            for (arr, which) in ((ta, 'a'), (tb, 'b')):
                if inG.any():
                    m = int(arr[inG].min())
                    if which == 'a':
                        min_a_G = m if min_a_G is None else min(min_a_G, m)
                    else:
                        min_b_G = m if min_b_G is None else min(min_b_G, m)
                if (~inG).any():
                    m = int(arr[~inG].min())
                    if which == 'a':
                        min_a_Gp = m if min_a_Gp is None else min(min_a_Gp, m)
                    else:
                        min_b_Gp = m if min_b_Gp is None else min(min_b_Gp, m)
                neg = np.nonzero(arr < 0)[0]
                if len(neg):
                    M0 = int(ks[neg[0]])
                    rec = (M0, q, p, int(L[neg[0]]), int(arr[neg[0]]), bool(inG[neg[0]]))
                    if which == 'a':
                        if first_neg_a is None or M0 < first_neg_a[0]:
                            first_neg_a = rec
                    else:
                        if first_neg_b is None or M0 < first_neg_b[0]:
                            first_neg_b = rec
            Gstd = np.where(inG, 2 * z0 - L - i, -z1)
            Gopt = np.maximum(-z1, 2 * z0 - L - i)
            d_std[ks] += np.diff(Gstd, prepend=0)
            d_opt[ks] += np.diff(Gopt, prepend=0)
            d_sa[ks] += sa_inc
            d_sb[ks] += sb_inc
            d_ta[ks] += np.diff(ta, prepend=0)
    Bstd = np.cumsum(d_std)[:Mmax + 1]
    Bopt = np.cumsum(d_opt)[:Mmax + 1]
    res['tot_sa_ok'] = bool(np.array_equal(np.cumsum(d_sa)[:Mmax + 1], target))
    res['tot_sb_ok'] = bool(np.array_equal(np.cumsum(d_sb)[:Mmax + 1], D * target))
    res['sum_terms_eq_bound'] = bool(np.array_equal(np.cumsum(d_ta)[:Mmax + 1], Bstd))
    res['min_a_G'] = min_a_G; res['min_a_Gp'] = min_a_Gp
    res['min_b_G'] = min_b_G; res['min_b_Gp'] = min_b_Gp
    res['first_neg_a'] = first_neg_a; res['first_neg_b'] = first_neg_b
    z0M = pc(w == 0)
    z2M = pc(w >= 2)
    res['Bstd'] = Bstd; res['Bopt'] = Bopt; res['z0'] = z0M; res['z2'] = z2M
    res['T'] = np.concatenate(([0], np.cumsum(np.maximum(w64[1:] - 2, 0))))
    return res


def cond_a(P):
    from fractions import Fraction
    P = sorted(P)
    return sum(Fraction(1, p) for p in P[1:]) <= 1


def cond_b(P):
    from fractions import Fraction
    P = sorted(P)
    lam = sum(Fraction(1, p) for p in P)
    for i, q in enumerate(P):
        if Fraction(2, 3) * (lam - Fraction(1, q)) + Fraction(i, q) > 1:
            return False
    return True
