"""
Referee 17: my own implementation of the saddle-point (Hildebrand-Tenenbaum) model

  Psi_HT(x) = x^a * zeta(a, p) / (a * sqrt(2 pi phi2(a))),
  phi1(a) = sum_{q<p} log q / (q^a - 1) = log x,
  phi2(a) = sum_{q<p} (log q)^2 q^a / (q^a - 1)^2,
  zeta(a, p) = prod_{q<p} (1 - q^-a)^-1,

and of the S / H / A counts of the centred window with real arguments (no floors):
  S = sum_{primes r>=p} (Psi(L/r) - Psi(X))^+,
  H = 2 [ (Psi(L/2) - Psi(X))^+ + sum_r (Psi(L/(2r)) - Psi(X))^+ ] (+1),
  A = Psi(L) - Psi(X),  X = L/t.
Everything is done in logarithms, so L may be 10^800.
"""
import numpy as np, math

def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i*i::i] = False
    return np.nonzero(s)[0]

class HT:
    def __init__(self, p):
        self.p = p
        qs = primes_upto(p - 1)
        self.lq = np.log(qs.astype(np.float64))

    def _phis(self, a):
        # a: (n,) array -> phi1, phi2, logzeta  each (n,)
        lq = self.lq[None, :]
        z = a[:, None] * lq
        em = np.expm1(z)                       # q^a - 1
        phi1 = (lq / em).sum(axis=1)
        phi2 = (lq * lq * np.exp(z) / (em * em)).sum(axis=1)
        logzeta = (-np.log(-np.expm1(-z))).sum(axis=1)
        return phi1, phi2, logzeta

    def alpha(self, logx, chunk=1500):
        logx = np.atleast_1d(np.asarray(logx, dtype=np.float64))
        out = np.empty_like(logx)
        K = self.lq.size
        for s in range(0, logx.size, chunk):
            lx = logx[s:s + chunk]
            # initial guess: small-alpha expansion  K/a - sum(lq)/2 = log x
            a = K / (lx + self.lq.sum() / 2)
            a = np.minimum(a, 0.95)
            for it in range(200):
                f1, f2, _ = self._phis(a)
                # Newton on g(b) = phi1(e^b) - log x with b = log a  (phi1 decreasing in a)
                step = (f1 - lx) / (f2 * a)    # d phi1/db = -phi2 * a
                bnew = np.log(a) + step
                bnew = np.minimum(bnew, np.log(a) + 1.0)
                bnew = np.maximum(bnew, np.log(a) - 1.0)
                anew = np.exp(bnew)
                done = np.max(np.abs(anew - a) / a) < 1e-15
                a = anew
                if done:
                    break
            out[s:s + chunk] = a
        return out

    def logpsi(self, logx, chunk=1500):
        logx = np.atleast_1d(np.asarray(logx, dtype=np.float64))
        a = self.alpha(logx, chunk)
        res = np.empty_like(logx)
        for s in range(0, logx.size, chunk):
            aa = a[s:s + chunk]
            _, f2, lz = self._phis(aa)
            res[s:s + chunk] = aa * logx[s:s + chunk] + lz - np.log(aa) - 0.5 * np.log(2 * math.pi * f2)
        return res, a

def model_profile(p, logL, ts, extra_rs_upto=None):
    """Return arrays over ts: S/Psi(L), H/Psi(L), A/Psi(L), plus log Psi(L), alpha(L).
    ts: array of real t (= L/X) values with t < p^2."""
    ts = np.asarray(ts, dtype=np.float64)
    assert ts.max() < p * p
    ht = HT(p)
    rmax = int(math.floor(ts.max()))
    rs = primes_upto(rmax)
    rs = rs[rs >= p].astype(np.float64)
    lr = np.log(rs)
    logs_args = np.concatenate([[logL, logL - math.log(2)], logL - np.log(ts), logL - lr, logL - math.log(2) - lr])
    lpsi, al = ht.logpsi(logs_args)
    l0 = lpsi[0]
    R = np.exp(lpsi - l0)
    nT = ts.size; nr = rs.size
    R_half = R[1]
    R_X = R[2:2 + nT]
    R_Lr = R[2 + nT:2 + nT + nr]          # decreasing in r
    R_L2r = R[2 + nT + nr:]
    cS = np.concatenate([[0.0], np.cumsum(R_Lr)])
    cH = np.concatenate([[0.0], np.cumsum(R_L2r)])
    # number of primes r with r <= t (for S) and with 2r <= t (for H)
    nS = np.searchsorted(rs, ts, side="right")
    nH = np.searchsorted(rs, ts / 2, side="right")
    S = cS[nS] - nS * R_X
    Hsum = cH[nH] - nH * R_X
    H = 2 * (np.maximum(R_half - R_X, 0) + Hsum)
    A = 1 - R_X
    return dict(S=S, H=H, A=A, logPsiL=l0, alphaL=al[0], ts=ts)

def model_exactargs(p, L, ts):
    """Model with the exact integer arguments of the formula (floors, a and a', +1), for comparison
    with exact counts at L < 2^64."""
    ht = HT(p)
    a = (L - 1) // 2; a2 = L - 1 - a
    tmax = max(ts)
    rs = [int(r) for r in primes_upto(tmax + 1) if r >= p]
    pts = [L, a, a2] + [L // t for t in ts] + [L // r for r in rs] + [a // r for r in rs] + [a2 // r for r in rs]
    uniq = sorted(set(pts))
    lp, _ = ht.logpsi(np.log(np.array(uniq, dtype=np.float64)))
    V = {u: math.exp(v) for u, v in zip(uniq, lp)}
    out = {}
    for t in ts:
        X = L // t
        PX = V[X]
        S = sum(max(V[L // r] - PX, 0) for r in rs)
        G = lambda y: max(V[y] - PX, 0) + sum(max(V[y // r] - PX, 0) for r in rs)
        H = G(a) + G(a2) + 1
        A = V[L] - PX
        out[t] = dict(S=S, H=H, A=A)
    return out
