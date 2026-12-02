"""
Heuristic extrapolation (saddle-point model, validated to 1e-4 in E/A against all exact profiles <= 1e19).
For prime p and length L (log10 given), optimise t = tau*p over a grid and report:
  frac   = (S - H)/S      share of the up-set's sources that cannot be placed (Hall shortfall / sources)
  S_abs  = S * Psi_HT(L)  number of sources (approximate absolute size)
  n_req  = max(S_abs + 1, (p L / 8)^(1/3))   smallest |A| for which max A = pL < 8 n^3 allows this instance
  F      = (S - H) * Psi_HT(L) / n_req       shortfall as a share of n in the restricted (Erdos) setting
"""
import numpy as np, math, sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ht_model import HT, primes_below

TAUS = [1.2, 1.4, 1.6, 1.8, 2.0, 2.3, 2.6, 3.0, 3.5, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 16, 18, 20, 25, 30]

def best(p, log10L, ht=None, taus=TAUS, ngrid=6000):
    ht = ht or HT(p)
    logL = log10L * math.log(10)
    ts = np.array([tau * p for tau in taus if tau * p < p * p])
    tmax = ts.max()
    rs = primes_below(int(tmax) + 2); rs = rs[rs >= p].astype(float)
    lo = logL - math.log(2 * tmax) - 0.01
    grid = np.linspace(lo, logL + 1e-9, ngrid)
    lp, al = ht.logpsi(grid)
    cs = lambda lx: np.interp(lx, grid, lp)
    lpsiL = float(cs(logL))
    f = lambda lx: np.exp(cs(lx) - lpsiL)
    PL2 = float(f(logL - math.log(2)))
    Pr = f(logL - np.log(rs)); P2r = f(logL - np.log(2 * rs))
    bestrow = None
    for t in ts:
        x = float(f(logL - math.log(t)))
        S = np.clip(Pr - x, 0, None).sum()
        H = 2 * (max(PL2 - x, 0) + np.clip(P2r - x, 0, None).sum())
        A = 1.0 - x
        row = dict(t=float(t), tau=float(t / p), S=S, H=H, EA=(S + A - H) / A, frac=(S - H) / S if S > 0 else -1)
        if bestrow is None or row["frac"] > bestrow["frac"]:
            bestrow = row
    alphaL = float(ht.alpha(np.array([logL]))[0])
    l10psi = lpsiL / math.log(10)
    l10S = math.log10(bestrow["S"]) + l10psi if bestrow["S"] > 0 else float("-inf")
    l10cube = (math.log10(p) + log10L - math.log10(8)) / 3
    l10n = max(l10S, l10cube)
    F = bestrow["frac"] * 10 ** (l10S - l10n) if bestrow["S"] > 0 else -1
    bestrow.update(p=p, log10L=log10L, alpha=alphaL, u=logL / math.log(p), log10_S=l10S,
                   log10_n=l10n, F=F)
    return bestrow

if __name__ == "__main__":
    # sanity: the certificate p=113, L=3e18, t=1356: exact frac = 196903489/214941171975
    ht = HT(113)
    r = best(113, math.log10(3e18), ht, taus=[12.0])
    print("check p=113 L=3e18 t=1356: model frac %.6f  exact %.6f   model S %.4g exact 2.149e11" %
          (r["frac"], 196903489 / 214941171975, 10 ** r["log10_S"]))
