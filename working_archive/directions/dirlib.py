"""
directions/dirlib.py -- the per-group weighted inequality of Theorem G, Step 3, in any weight direction,
for centred (and off-centre) windows N + [-a, a'] with N divisible by q^e > L for every prime q < p.

Setting (group (p, 1), window length L).  A weight on the primes q < p is z_q = lam * zt_q with
zt_q = A*log q + B*c_q >= 0 (A, B >= 0 reals, c_q small integers).  So w(m) = lam * key(m) with
key(m) = A*log m + B*v(m), v(m) = sum c_q v_q(m).  For a threshold t put U_t = {p-smooth m : key(m) > t}.

  sources  S(t) = #{u <= L : P+(u) >= p, key(m_p(u)) > t}  = sum_{m in U_t, m <= L} (Phi(L/m) - 1)
  hosts    H(t) = #{b in J : key(m_p(b)) > t}             = 1 + sum_{m in U_t} (Phi(a/m) + Phi(a'/m))

Phi(y) = number of p-rough integers in [1, y] (1 included).  This uses m_p(N +- i) = m_p(i) for 0 < i < L.

Step 3 for this group, with the sources restricted to a set T of n of them (the worst T is the n with the
largest key), reads   lam * int_{t1}^{t2} [ H(t) - min(S(t), n) ] dt >= 0,
where t2 = 1/lam and t1 = (1 - z_p)/lam.  Constraints: z_p in (0, 1] <=> 0 <= t1 < t2, and
z_q <= 1 <=> t2 >= max_q zt_q.  The LOSS is the amount by which this fails:
  loss(t1, t2, n) = (1/t2) * int_{t1}^{t2} [ min(S(t), n) - H(t) ] dt,
reported as loss/n (the referee-17 normalisation) and as rho = loss / (source weight in the group).

Counting.  The p-smooth m <= L are counted by a 2-D lattice dynamic programme over (round(log m / delta), v(m)),
log q rounded to a multiple of delta (the referee-17 method with one more coordinate).  Phi is exact up to
SIEVE_MAX by a sieve, and above that it is computed exactly (Legendre over the primes 19..p-1 with a periodic
table for the primes up to 17) on a grid in log x and interpolated in Phi(x)/x.
"""
import math
import numpy as np

SIEVE_MAX = 10 ** 7


def primes_upto(n):
    n = int(n)
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


class Phi:
    """Phi(y) = #{1 <= k <= y : k has no prime factor < p}, vectorised, for 0 <= y <= xmax."""

    def __init__(self, p, xmax, sieve_max=SIEVE_MAX, grid_step=0.005):
        self.p = p
        self.qs = primes_upto(p - 1)
        smax = int(min(sieve_max, max(xmax * 1.01 + 10, 10)))
        rough = np.ones(smax + 1, dtype=bool)
        rough[0] = False
        for q in self.qs.tolist():
            rough[q::q] = False
        self.cum = np.cumsum(rough, dtype=np.int64)  # cum[y] = Phi(y) for y <= smax
        self.smax = smax
        self.xmax = float(xmax)
        self.spline = None
        if xmax > smax:
            # periodic part: primes <= 17 (or all primes < p if p <= 17)
            small = [q for q in self.qs.tolist() if q <= 17]
            self.R = [q for q in self.qs.tolist() if q > 17]
            P0 = 1
            for q in small:
                P0 *= q
            self.P0 = P0
            t = np.ones(P0, dtype=bool)
            for q in small:
                t[0::q] = False
            self.T = np.concatenate([[0], np.cumsum(t[1:], dtype=np.int64)])  # T[y] = #{1<=j<=y coprime to P0}
            self.phiP0 = int(np.count_nonzero(t[1:]))  # #{1 <= j <= P0 coprime to P0}; P0 itself is not
            # products of distinct primes of R up to xmax, with Moebius sign
            ds = [1.0]
            sg = [1]
            for r in self.R:
                add_d, add_s = [], []
                for d, s in zip(ds, sg):
                    if d * r <= self.xmax * (1 + 1e-12):
                        add_d.append(d * r)
                        add_s.append(-s)
                ds += add_d
                sg += add_s
            o = np.argsort(ds)
            self.d = np.asarray(ds, dtype=np.float64)[o]
            self.sg = np.asarray(sg, dtype=np.int64)[o]
            self.d_int = np.where(self.d < 2.0 ** 62, self.d, 0).astype(np.int64)
            # exact values on a grid of log x, then interpolate Phi(x)/x (cached on disk)
            lo, hi = math.log(smax) - 0.05, math.log(self.xmax) + 0.05
            ng = int(math.ceil((hi - lo) / grid_step)) + 1
            import os
            cache = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cache",
                                 "phi_p%d_x%.6e_s%d_g%g.npz" % (p, self.xmax, smax, grid_step))
            if os.path.exists(cache):
                z = np.load(cache)
                self.glog, self.gc = z["glog"], z["gc"]
            else:
                # step grid_step up to log x = 46 (1e20), 4x coarser to 92, 20x coarser beyond:
                # Phi(x)/x varies like rho(u)/log p there, which is tiny once u = log x / log p > 10
                pieces = [np.arange(lo, min(hi, 46.0), grid_step)]
                if hi > 46.0:
                    pieces.append(np.arange(46.0, min(hi, 92.0), 4 * grid_step))
                if hi > 92.0:
                    pieces.append(np.arange(92.0, hi, 20 * grid_step))
                pieces.append(np.array([hi]))
                self.glog = np.unique(np.concatenate(pieces))
                vals = np.array([self._legendre(math.exp(g)) for g in self.glog])
                self.gc = vals / np.exp(self.glog)
                os.makedirs(os.path.dirname(cache), exist_ok=True)
                np.savez(cache, glog=self.glog, gc=self.gc)
            from scipy.interpolate import CubicSpline
            self.spline = CubicSpline(self.glog, self.gc)

    def _phi0(self, y):
        """number of 1 <= j <= y coprime to P0, y int64 array (exact) or float (approximate for huge y)."""
        return (y // self.P0) * self.phiP0 + self.T[y % self.P0]

    def _legendre(self, x):
        k = int(np.searchsorted(self.d, x, side="right"))
        if x < 2.0 ** 62:
            xi = int(x)
            y = xi // self.d_int[:k]
            return float(np.dot(self.sg[:k], self._phi0(y)))
        # huge x: exact (up to float rounding of x/d) where x/d < 2^62, else phi0(y) = y*phiP0/P0 + O(P0)
        y = x / self.d[:k]
        sg = self.sg[:k].astype(np.float64)
        sm = y < 2.0 ** 62
        tot = float(np.dot(sg[sm], self._phi0(np.floor(y[sm]).astype(np.int64)).astype(np.float64)))
        tot += float(np.dot(sg[~sm], y[~sm] * (self.phiP0 / self.P0)))
        return tot

    def exact(self, x):
        x = float(x)
        if x < 1:
            return 0.0
        if x <= self.smax:
            return float(self.cum[int(x)])
        return self._legendre(x)

    def __call__(self, y):
        y = np.asarray(y, dtype=np.float64)
        out = np.zeros_like(y)
        m1 = (y >= 1) & (y <= self.smax)
        out[m1] = self.cum[np.floor(y[m1]).astype(np.int64)]
        m2 = y > self.smax
        if m2.any() and self.spline is None:
            raise ValueError("Phi evaluated above its range")
        if m2.any():
            ly = np.log(y[m2])
            out[m2] = self.spline(ly) * y[m2]
        return out


def smooth_hist(p, logL, delta, c, mode="round"):
    """Hist[i, v - vmin] = #{p-smooth m : sum_q e_q * r_q = i, v(m) = v}, r_q = rounded log q / delta,
    for 0 <= i <= N = floor(logL/delta).  c: dict prime -> integer coefficient (missing = 0)."""
    qs = primes_upto(p - 1).tolist()
    N = int(math.floor(logL / delta))
    cpos = max([c.get(q, 0) for q in qs] + [0])
    cneg = min([c.get(q, 0) for q in qs] + [0])
    # v(m) <= cpos * (number of prime factors of m with c > 0) <= cpos * logL / log(smallest such prime)
    qpos = min([q for q in qs if c.get(q, 0) > 0] + [10 ** 9])
    qneg = min([q for q in qs if c.get(q, 0) < 0] + [10 ** 9])
    vmax = cpos * (int(math.floor(logL / math.log(qpos))) + 2) if cpos > 0 else 0
    vmin = cneg * (int(math.floor(logL / math.log(qneg))) + 2) if cneg < 0 else 0
    W = vmax - vmin + 1
    H = np.zeros((N + 1, W), dtype=np.float64)
    H[0, -vmin] = 1.0
    for q in qs:
        v = math.log(q) / delta
        dl = max(1, {"floor": math.floor(v), "ceil": math.ceil(v), "round": int(round(v))}[mode])
        dv = int(c.get(q, 0))
        for start in range(dl, N + 1, dl):
            end = min(start + dl, N + 1)
            src = H[start - dl:end - dl]
            if dv > 0:
                H[start:end, dv:] += src[:, :W - dv]
            elif dv < 0:
                H[start:end, :W + dv] += src[:, -dv:]
            else:
                H[start:end] += src
    return H, vmin


class Group:
    """Everything for one (p, L, delta, c): the histogram and per-bin source/host counts."""

    def __init__(self, p, L, delta, c, phi=None, mode="round"):
        self.p, self.L, self.delta, self.c = p, float(L), delta, dict(c)
        self.logL = math.log(self.L)
        self.qs = primes_upto(p - 1)
        self.hist, self.vmin = smooth_hist(p, self.logL, delta, self.c, mode)
        self.N = self.hist.shape[0] - 1
        self.W = self.hist.shape[1]
        self.v = np.arange(self.W) + self.vmin
        self.x = np.exp(self.logL - np.arange(self.N + 1) * delta)  # L/m for bin i
        self.phi = phi if phi is not None else Phi(p, self.L)
        self.svec = np.maximum(self.phi(self.x) - 1.0, 0.0)
        self._split = None

    def set_split(self, frac_a=0.5):
        """window N + [-a, a'] with a = floor((L-1)*frac_a), a' = L - 1 - a."""
        a = math.floor((self.L - 1) * frac_a)
        a2 = self.L - 1 - a
        hvec = self.phi(self.x * (a / self.L)) + self.phi(self.x * (a2 / self.L))
        # suffix sums over i, per v-slice (column blocks, to keep temporaries small)
        self.SS = self.SH = None
        SS = np.zeros((self.N + 2, self.W))
        SH = np.zeros((self.N + 2, self.W))
        for j0 in range(0, self.W, 8):
            j1 = min(j0 + 8, self.W)
            blk = self.hist[:, j0:j1]
            SS[:-1, j0:j1] = np.cumsum((blk * self.svec[:, None])[::-1], axis=0)[::-1]
            SH[:-1, j0:j1] = np.cumsum((blk * hvec[:, None])[::-1], axis=0)[::-1]
        self.SS, self.SH = SS, SH
        self._split = frac_a

    def size_curve(self, taus):
        """frac = (S - H)/S for the size up-sets {m > L/(tau p)} (comparison with referee 17)."""
        out = []
        for tau in taus:
            X = self.L / (tau * self.p)
            S, H = self.size_upset(X)
            out.append((S - H) / S)
        return out

    def zt(self, A, B):
        return np.array([A * math.log(q) + B * self.c.get(int(q), 0) for q in self.qs.tolist()])

    def curves(self, A, B, tgrid):
        """S(t), H(t) on a grid of thresholds, for key = A*log m + B*v."""
        tg = np.asarray(tgrid, dtype=np.float64)[:, None]
        if A > 0:
            istar = np.floor((tg - B * self.v[None, :]) / (A * self.delta)) + 1
            istar = np.clip(istar, 0, self.N + 1).astype(np.int64)
        else:
            istar = np.where(B * self.v[None, :] > tg, 0, self.N + 1).astype(np.int64)
        cols = np.broadcast_to(np.arange(self.W)[None, :], istar.shape)
        S = self.SS[istar, cols].sum(axis=1)
        H = 1.0 + self.SH[istar, cols].sum(axis=1)
        return S, H

    def size_upset(self, X):
        """S, H for the up-set {m > X} (validation against the certified counts)."""
        i0 = int(math.floor(math.log(X) / self.delta)) + 1
        return self.SS[i0].sum(), 1.0 + self.SH[i0].sum()


def worst_loss(S, H, tgrid, ztmax, nmin=1.0, nn=400):
    """max over 0 <= t1 < t2 (t2 >= ztmax) and n >= nmin of loss/n, and the same for rho.
    S, H on an increasing grid tgrid starting at 0 (piecewise constant on [t_g, t_{g+1}))."""
    tg = np.asarray(tgrid)
    dt = np.diff(tg)
    S0, H0 = S[:-1], H[:-1]
    Spos = S0[S0 > 0]
    if Spos.size == 0:
        return dict(loss_n=0.0)
    ns = np.unique(np.concatenate([np.geomspace(max(nmin, Spos.min()), Spos.max(), nn), Spos[::max(1, Spos.size // 200)]]))
    ns = ns[ns >= nmin]
    best = dict(loss_n=0.0, rho=0.0)
    t2 = tg[1:]
    ok = t2 >= ztmax
    G1 = S0.size
    for chunk in np.array_split(ns, max(1, ns.size // 50)):
        f = (np.minimum(S0[None, :], chunk[:, None]) - H0[None, :]) * dt[None, :]
        # Kadane: best sum of f over [g1, g] for each g, without a running total (a running total over
        # the huge negative values at small t loses all precision when L is large)
        gain = np.empty_like(f)
        start = np.empty(f.shape, dtype=np.int64)
        cur = np.full(chunk.size, -np.inf)
        st = np.zeros(chunk.size, dtype=np.int64)
        for g in range(G1):
            restart = ~(cur > 0)
            st = np.where(restart, g, st)
            cur = np.where(restart, f[:, g], cur + f[:, g])
            gain[:, g] = cur
            start[:, g] = st
        gain = np.maximum(gain, 0.0)
        val = gain / t2[None, :] / chunk[:, None]
        val[:, ~ok] = -np.inf
        k = np.unravel_index(np.argmax(val), val.shape)
        if val[k] > best["loss_n"]:
            n = chunk[k[0]]
            g2 = k[1] + 1
            g1 = int(start[k])
            src_w = float(np.sum(np.minimum(S0[g1:g2], n) * dt[g1:g2]))
            best = dict(loss_n=float(val[k]), n=float(n), t1=float(tg[g1]), t2=float(tg[g2]),
                        z_p=float(1 - tg[g1] / tg[g2]), rho=float(gain[k] / max(src_w, 1e-300)))
    return best
