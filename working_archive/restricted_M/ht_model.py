"""
Saddle-point (Hildebrand-Tenenbaum) model of Psi(x) = #{n <= x : all prime factors < p},
used ONLY as a heuristic to extrapolate the centred-window Hall test beyond 64-bit range.

  phi1(s) = sum_{q<p} log q / (q^s - 1),   phi2(s) = sum_{q<p} (log q)^2 q^s / (q^s - 1)^2,
  log zeta(s) = -sum_{q<p} log(1 - q^-s),  alpha(x) solves phi1(alpha) = log x,
  Psi_HT(x) = x^alpha zeta(alpha) / (alpha sqrt(2 pi phi2(alpha))).

Centred window of length L, up-set {smooth m > X}, X = L/t (t < p^2), real-valued (no floors):
  S = sum_{primes r >= p} (Psi(L/r) - Psi(X))^+                      (sources)
  H = 2[(Psi(L/2) - Psi(X))^+ + sum_r (Psi(L/2r) - Psi(X))^+] + 1     (hosts)
  A = Psi(L) - Psi(X),  E = S + A - H,  Hall fails iff S > H iff E/A > 1.
"""
import numpy as np, math

def primes_below(n):
    n = int(n)
    if n < 3: return np.array([], dtype=np.int64)
    s = np.ones(n, dtype=bool); s[:2] = False
    for i in range(2, int(n**0.5) + 1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0].astype(np.int64)

class HT:
    def __init__(self, p):
        self.p = p
        q = primes_below(p).astype(float)
        self.lq = np.log(q)

    def _phi1(self, s):            # s: array (K,)
        e = np.exp(np.outer(s, self.lq))           # q^s
        return (self.lq / (e - 1.0)).sum(axis=1)

    def _phi12(self, s):
        e = np.exp(np.outer(s, self.lq))
        return (self.lq / (e - 1.0)).sum(axis=1), (self.lq**2 * e / (e - 1.0)**2).sum(axis=1)

    def alpha(self, logx, chunk=400):
        logx = np.atleast_1d(np.asarray(logx, dtype=float))
        out = np.empty_like(logx)
        for c in range(0, logx.size, chunk):
            lx = logx[c:c+chunk]
            lo = np.full(lx.shape, 1e-9); hi = np.full(lx.shape, 3.0)
            for _ in range(30):                     # phi1 is decreasing in s: bisection ...
                mid = 0.5 * (lo + hi)
                big = self._phi1(mid) > lx
                lo = np.where(big, mid, lo); hi = np.where(big, hi, mid)
            s = 0.5 * (lo + hi)
            for _ in range(4):                      # ... then Newton (phi1' = -phi2)
                f1, f2 = self._phi12(s)
                s = s + (f1 - lx) / f2
            out[c:c+chunk] = s
        return out

    def logpsi(self, logx, chunk=400):
        logx = np.atleast_1d(np.asarray(logx, dtype=float))
        a = self.alpha(logx)
        res = np.empty_like(logx)
        for c in range(0, logx.size, chunk):
            aa = a[c:c+chunk]
            e = np.exp(np.outer(aa, self.lq))
            logzeta = -np.log1p(-1.0 / e).sum(axis=1)
            phi2 = (self.lq**2 * e / (e - 1.0)**2).sum(axis=1)
            res[c:c+chunk] = aa * logx[c:c+chunk] + logzeta - np.log(aa) - 0.5 * np.log(2 * math.pi * phi2)
        return res, a

def centred(p, logL, ts, ht=None):
    """Model S, H, A, E/A for each t in ts (centred window, up-set {m > L/t}). logL natural log."""
    ht = ht or HT(p)
    ts = np.asarray(ts, dtype=float)
    assert ts.max() < p * p
    rs = primes_below(int(ts.max()) + 2); rs = rs[rs >= p].astype(float)
    pts = np.concatenate([[logL, logL - math.log(2)], logL - np.log(rs), logL - np.log(2 * rs), logL - np.log(ts)])
    lp, _ = ht.logpsi(pts)
    ps = np.exp(lp - lp[0])                    # everything relative to Psi(L)
    PL, PL2 = ps[0], ps[1]
    nr = len(rs)
    Pr, P2r, PX = ps[2:2+nr], ps[2+nr:2+2*nr], ps[2+2*nr:]
    out = []
    for j, t in enumerate(ts):
        x = PX[j]
        S = np.clip(Pr - x, 0, None).sum()
        H = 2 * (max(PL2 - x, 0) + np.clip(P2r - x, 0, None).sum())
        A = PL - x
        out.append(dict(t=t, S=S, H=H, A=A, EA=(S + A - H) / A))
    return out, math.exp(lp[0])   # values are in units of Psi(L); second item is Psi_HT(L)
