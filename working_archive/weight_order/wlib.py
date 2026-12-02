"""
weight_order/wlib.py -- per-group statements of the hinge decomposition for an
arbitrary order of the primes and two drop rules, computed exactly on actual
windows.

Setting (see NOTES.md).  Weights z_q = Z_q / D (integers Z_q in [0, D]) on a finite
set Q of primes; w(n) = sum z_q v_q(n).  A total order "prec" on Q.  For a prime p
in Q, H_p = primes of Q before p, T_p = primes of Q after p.

Identity (any order):  (w(n) - 1)^+ = sum over (p, j), p^j | n, of
    ell( w_{H_p}(n) + (j-1) z_p , z_p ),   ell(s, z) = (s+z-1)^+ - (s-1)^+.
Summing over a set X:  sum_{n in X} (w(n)-1)^+ = sum_{p,j} sum_{c in X/p^j} ell(...).

Drop rules for the interval side (k <= M, term (p, j) of k, u = k / p^j):
  'last' : drop the last term in the order (Theorem G when the order is increasing):
           kept iff v_p(u) >= 1 or u has a prime of T_p or a prime outside Q
           (a prime outside Q has weight 0 and is placed after Q, so then the last
           term is a weight-0 term and nothing of weight is dropped).
  'tail' : drop the longest tail of total weight <= 1:
           kept iff (v_p(u) + 1) z_p + w_{T_p}(u) > 1.
Either way the kept terms of k add up to at least (w(k) - 2)^+.

Per group (p, j), L = floor(M / p^j), J = I/p^j (all of it), threshold
theta = T / D with T in [D - j Z_p, D - (j-1) Z_p) and T >= 0:
    hosts   H(T) = #{c in J      : W_H(c) > T}
    sources S(T) = #{u <= L kept : W_H(u) > T}
The threshold statement (W) is H(T) >= S(T) for every such T.  Its integral over
T is the per-group weighted inequality; summed over groups it is (H_2) minus slack.

All arithmetic is in integers (units of 1/D), so there is no rounding.
"""
import math
import numpy as np


def primes_upto(n):
    if n < 2:
        return []
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return [int(x) for x in np.nonzero(s)[0]]


def vals_window(start, length, q):
    """v_q(start + i) for i in [0, length), start a (possibly huge) positive int."""
    v = np.zeros(length, dtype=np.int32)
    qe = q
    e = 1
    while True:
        r = (-start) % qe
        if r >= length:
            break
        idx = np.arange(r, length, qe)
        v[idx] += 1
        if idx.size == 1:
            n = (start + int(idx[0])) // qe
            extra = 0
            while n % q == 0:
                n //= q
                extra += 1
            v[idx[0]] += extra
            break
        qe *= q
        e += 1
    return v


def centred_N(M, primes):
    """N divisible by q^e > M for every q in primes."""
    N = 1
    for q in primes:
        e = 1
        while q ** e <= M:
            e += 1
        N *= q ** e
    return N


class Instance:
    """One weight, one M, one window I = [x+1, x+M]."""

    def __init__(self, Z, D, M, x):
        self.Z = {q: int(z) for q, z in Z.items() if z > 0}
        self.D = int(D)
        self.M = int(M)
        self.x = int(x)
        self.Q = sorted(self.Z)

    # ---- helpers ----------------------------------------------------------
    def _arrays(self, start, length):
        """valuations of every prime of Q on [start, start+length), and a flag
        'has a prime outside Q' (only needed for the 'last' rule)."""
        V = {q: vals_window(start, length, q) for q in self.Q}
        return V

    def _outside_flag_interval(self, L, above=None):
        """u in [1, L]: True if u has a prime factor outside Q (and, if `above` is
        given, larger than `above`).  Weight-0 primes are placed by SIZE in the
        increasing order of Theorem G, so for that order only the outside primes
        larger than p come after p."""
        r = np.arange(1, L + 1, dtype=np.int64)
        for q in self.Q:
            qe = q
            while qe <= L:
                idx = np.arange(qe - 1, L, qe)
                r[idx] //= q
                qe *= q
        if above is not None:
            # divide out the outside primes <= above as well
            for q in primes_upto(min(above, L)):
                if q in self.Z:
                    continue
                qe = q
                while qe <= L:
                    idx = np.arange(qe - 1, L, qe)
                    r[idx] //= q
                    qe *= q
        return r > 1

    # ---- direct sums --------------------------------------------------------
    def hinge_sides(self):
        D = self.D
        Vi = self._arrays(self.x + 1, self.M)
        Wi = np.zeros(self.M, dtype=np.int64)
        for q in self.Q:
            Wi += self.Z[q] * Vi[q]
        Vk = self._arrays(1, self.M)
        Wk = np.zeros(self.M, dtype=np.int64)
        for q in self.Q:
            Wk += self.Z[q] * Vk[q]
        rhs = int(np.maximum(Wi - D, 0).sum())          # sum_b (w(b)-1)^+   (units 1/D)
        lhs = int(np.maximum(Wk - 2 * D, 0).sum())      # sum_k (w(k)-2)^+
        all1 = int(np.maximum(Wk - D, 0).sum())         # sum_k (w(k)-1)^+
        n2 = int((Wk > 2 * D).sum())
        return dict(rhs=rhs, lhs=lhs, all1=all1, n2=n2)

    # ---- per-group analysis --------------------------------------------------
    def groups(self, order, rule):
        """order: list of the primes of Q (all of them) in the chosen order.
        rule: 'tail' or 'last'.  Returns a list of per-group records and totals."""
        D, M, x = self.D, self.M, self.x
        assert sorted(order) == self.Q
        pos = {q: i for i, q in enumerate(order)}
        # interval [1, M]: valuations once
        Vk = self._arrays(1, M)
        Wk_total = np.zeros(M, dtype=np.int64)
        for q in self.Q:
            Wk_total += self.Z[q] * Vk[q]
        out_flag = self._outside_flag_interval(M) if rule == 'lastall' else None
        out_cache = {}
        lpf = None
        zarr = None
        if rule in ('hyb', 'mix'):
            assert order == sorted(order), 'hyb/mix are defined for the increasing order'
            lpf = np.ones(M + 1, dtype=np.int64)        # lpf[n-1] = largest prime factor of n
            big = np.ones(M + 1, dtype=np.int64)
            for q in primes_upto(M):
                big[q::q] = q                           # ascending q: ends with the largest
            lpf = big[1:]                               # index u-1 -> P+(u); P+(1) = 1
            zarr = np.zeros(M + 2, dtype=np.int64)
            for q in self.Q:
                if q <= M + 1:
                    zarr[q] = self.Z[q]
        # has-a-T-prime flag needs suffix information: build cumulative arrays in order
        recs = []
        tot_win = 0
        tot_kept = 0
        tot_src_all = 0
        for p in order:
            Zp = self.Z[p]
            Hset = [q for q in order if pos[q] < pos[p]]
            Tset = [q for q in order if pos[q] > pos[p]]
            j = 1
            while True:
                pj = p ** j
                L = M // pj
                if L == 0 and (x + M) // pj - (x // pj) == 0:
                    break
                # ---- sources: u in [1, L] (u = k / p^j)
                WH_u = np.zeros(L, dtype=np.int64)
                for q in Hset:
                    WH_u += self.Z[q] * Vk[q][:L]
                vp_u = Vk[p][:L]
                WT_u = Wk_total[:L] - WH_u - Zp * vp_u
                sh = np.zeros(L, dtype=np.int64)    # per-source threshold shift (units 1/D)
                if rule == 'tail':
                    kept = (vp_u + 1) * Zp + WT_u > D
                elif rule == 'shift':
                    kept = np.ones(L, dtype=bool)   # every u; its value is shifted by D
                    sh[:] = D
                elif rule in ('hyb', 'mix'):
                    # increasing order of size assumed (Theorem G's order, weight-0 primes by size)
                    if lpf is None:
                        raise ValueError('hyb/mix need the increasing order')
                    Pu = lpf[:L]                                   # largest prime of u (1 for u = 1)
                    Pk = np.maximum(Pu, p)
                    is_last = Pu < p                              # u p-smooth: term (p, j) is k's last
                    Wk = Wk_total[:L] + j * Zp
                    zP = zarr[Pk]
                    ell_last = np.minimum(zP, np.maximum(Wk - D, 0))
                    kept = ~is_last
                    sh = D - ell_last
                    if rule == 'mix':
                        kvals = np.arange(1, L + 1, dtype=np.int64) * pj
                        classA = Pk.astype(np.int64) ** 2 > kvals    # largest prime exceeds the rest
                        kept = np.where(classA, ~is_last, True)
                        sh = np.where(classA, D - ell_last, D)
                else:
                    hasT = np.zeros(L, dtype=bool)
                    for q in Tset:
                        hasT |= Vk[q][:L] > 0
                    if rule == 'lastall':          # every weight-0 prime counts as after p
                        of = out_flag[:L]
                    else:                          # 'last': weight-0 primes by size (Theorem G)
                        if p not in out_cache:
                            out_cache[p] = self._outside_flag_interval(M, above=p)
                        of = out_cache[p][:L]
                    kept = (vp_u >= 1) | hasT | of
                # ---- hosts: c in I/p^j
                b0 = ((x + 1 + pj - 1) // pj) * pj
                c0 = b0 // pj
                cnt = (x + M) // pj - (x // pj)
                WH_c = np.zeros(cnt, dtype=np.int64)
                for q in Hset:
                    WH_c += self.Z[q] * vals_window(c0, cnt, q)
                # ---- thresholds
                lo = max(0, D - j * Zp)
                hi = D - (j - 1) * Zp          # exclusive
                sv = np.sort(WH_u[kept] - sh[kept])
                hv = np.sort(WH_c)
                av = np.sort(WH_u)             # all u <= L (for the share E/A)
                cand = np.unique(np.concatenate([[lo], sv[(sv >= lo) & (sv < hi)],
                                                 hv[(hv >= lo) & (hv < hi)]]))
                worst = None
                worst_share = 0.0
                if hi > lo and cand.size:
                    Hc = cnt - np.searchsorted(hv, cand, side='right')
                    Sc = sv.size - np.searchsorted(sv, cand, side='right')
                    Ac = av.size - np.searchsorted(av, cand, side='right')
                    gap = Hc - Sc
                    k = int(np.argmin(gap))
                    worst = (int(gap[k]), int(cand[k]), int(Hc[k]), int(Sc[k]))
                    # E = #([1,L] in U) - #(J in U), A = #([1,L] in U, dropped)
                    E = Ac - Hc
                    A = Ac - Sc
                    with np.errstate(divide='ignore', invalid='ignore'):
                        shr = np.where(A > 0, E / np.maximum(A, 1), np.where(E > 0, np.inf, 0.0))
                    worst_share = float(np.max(shr))
                # ---- integrated per-group inequality (ell terms)
                s_c = WH_c + (j - 1) * Zp
                s_u = WH_u + (j - 1) * Zp
                ell_c = np.maximum(s_c + Zp - D, 0) - np.maximum(s_c - D, 0)
                ell_u = np.maximum(s_u + Zp - D, 0) - np.maximum(s_u - D, 0)
                win = int(ell_c.sum())
                s2 = (s_u - sh)[kept]
                kp = int((np.maximum(s2 + Zp - D, 0) - np.maximum(s2 - D, 0)).sum())
                tot_win += win
                tot_kept += kp
                tot_src_all += int(ell_u.sum())
                recs.append(dict(p=p, j=j, L=L, cnt=cnt, win=win, kept=kp,
                                 worst=worst, share=worst_share))
                j += 1
        return recs, dict(win=tot_win, kept=tot_kept, all=tot_src_all)


def order_increasing(Z):
    return sorted(Z)


def order_decreasing_weight(Z, tie='dec'):
    if tie == 'dec':
        return sorted(Z, key=lambda q: (-Z[q], -q))
    return sorted(Z, key=lambda q: (-Z[q], q))
