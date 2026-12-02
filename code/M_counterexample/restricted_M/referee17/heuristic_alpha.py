"""
Referee 17: the heuristic "frac -> 1" at fixed alpha, and the local estimate Psi(x/d) ~ d^-alpha Psi(x).

For alpha0 in a list and p growing, L is chosen with alpha(L, p) = alpha0 (log L = phi1(alpha0)).
Reported, from the HT model:
  frac at tau = 2 and the best frac over tau in [1.05, 30] (with its tau), log10 S,
  instance condition S >= (pL/8)^(1/3)  (log10 margin),
  the same two fracs computed instead with the pure local estimate R(d) = d^-alpha0 ("loc"),
  the largest relative deviation of the HT ratio Psi(L/d)/Psi(L) from d^-alpha0 for 1 <= d <= 4p,
  the heuristic prediction at t = 2p:  S/Psi(L) ~ sum_{p<=r<2p} (r^-a - (2p)^-a),  H/Psi(L) ~ 2(2^-a - (2p)^-a).
"""
import sys, math, json, time
import numpy as np
from ht17 import HT, primes_upto
from big_cases import SH_from_R

def run(p, alpha0, h=2e-4):
    t0 = time.time()
    ht = HT(p)
    a = np.array([alpha0])
    f1, f2, lz = ht._phis(a)
    logL = float(f1[0])
    # grid of log d: [0, log 2] and [log p - 0.05, log(61 p)]
    g = np.unique(np.concatenate([np.arange(0, math.log(2) + h, h),
                                  np.arange(math.log(p) - 0.05, math.log(61 * p) + h, h)]))
    lp, al = ht.logpsi(logL - g, chunk=400)
    lr = lp - lp[0]
    R = lambda d: np.exp(np.interp(np.log(d), g, lr))
    Rloc = lambda d: np.asarray(d, dtype=np.float64) ** (-alpha0)
    rs = primes_upto(31 * p); rs = rs[rs >= p].astype(np.float64)
    taus = np.concatenate([np.linspace(1.05, 4, 591), np.linspace(4.05, 30, 520)])
    ts = taus * p
    out = {}
    for name, Rf in (("ht", R), ("loc", Rloc)):
        S, H, A = SH_from_R(Rf, p, ts, rs)
        fr = (S - H) / S
        i = int(np.argmax(fr)); i2 = int(np.argmin(np.abs(taus - 2)))
        out[name] = dict(frac2=fr[i2], fbest=fr[i], tau_best=taus[i], S2=S[i2], Sbest=S[i], H2=H[i2])
    # local estimate deviation for 1 <= d <= 4p (on the grid points in range)
    sel = (np.exp(g) <= 4 * p)
    dev = np.max(np.abs(np.exp(lr[sel] + alpha0 * g[sel]) - 1))
    # heuristic prediction at t = 2p
    r2 = rs[rs < 2 * p]
    S_heur = float(np.sum(r2 ** -alpha0 - (2 * p) ** -alpha0))
    H_heur = 2 * (2 ** -alpha0 - (2 * p) ** -alpha0)
    l0 = lp[0]
    log10S = (l0 + math.log(out["ht"]["Sbest"])) / math.log(10)
    log10L = logL / math.log(10)
    need = (math.log10(p) + log10L - math.log10(8)) / 3
    rec = dict(p=p, alpha=alpha0, log10L=round(log10L, 2), u=round(logL / math.log(p), 2),
               frac_tau2=round(float(out["ht"]["frac2"]), 4), frac_best=round(float(out["ht"]["fbest"]), 4),
               tau_best=round(float(out["ht"]["tau_best"]), 3),
               frac_tau2_loc=round(float(out["loc"]["frac2"]), 4), frac_best_loc=round(float(out["loc"]["fbest"]), 4),
               heur_frac_tau2=round((S_heur - H_heur) / S_heur, 4),
               S_over_H_tau2=round(float(out["ht"]["S2"] / out["ht"]["H2"]), 3),
               heur_S_over_H=round(S_heur / H_heur, 3),
               p_pow_1ma_over_logp=round(p ** (1 - alpha0) / math.log(p), 3),
               local_dev_max_d_le_4p=float("%.3g" % dev),
               log10S=round(log10S, 2), instance_margin_log10=round(log10S - need, 2),
               secs=round(time.time() - t0, 1))
    return rec

if __name__ == "__main__":
    alphas = [float(v) for v in sys.argv[1].split(",")]
    ps = [int(v) for v in sys.argv[2].split(",")]
    for a0 in alphas:
        for p in ps:
            print(json.dumps(run(p, a0)), flush=True)
