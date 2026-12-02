"""
Referee 17: the model at the four large cases, and checks of the heuristic.

For each (p, L): over t = tau*p, tau in [2, 30], frac(t) = (S-H)/S is maximised (direct model
evaluation at every needed argument, fine grid then golden refinement); reported: tau*, frac*, log10 S,
log10 H, alpha(L,p), E/A at tau*, the instance condition S >= (pL/8)^(1/3), and the optimum of E/A
(which need not be at the same tau).
A wider scan (tau up to min(p-1, 3000)) uses log-Psi interpolated on a fine grid in log d (checked
against the direct evaluation on [2, 30]); it gives the range of t where S > H, and the weighted loss
  W = (1/log(L/T1)) * int_{T1}^{T2} (S - H)(T) dlog T     over the deficient interval [T1, T2],
which is the largest loss in the per-group *weighted* inequality of Theorem G, step 3, for weights in
the direction z_q = kappa*log q (q < p), as derived in REPORT.md.
"""
import sys, math, json, time
import numpy as np
from ht17 import HT, primes_upto

def make_R(p, logL, dmax, h=2e-4):
    """R(d) = Psi(L/d)/Psi(L) by interpolation of log Psi on a grid in log d (0 .. log dmax)."""
    ht = HT(p)
    g = np.arange(0.0, math.log(dmax) + 2 * h, h)
    lp, al = ht.logpsi(logL - g, chunk=600)
    l0 = lp[0]
    lr = lp - l0
    def R(d):
        return np.exp(np.interp(np.log(d), g, lr))
    return R, l0, al[0], ht

def SH_from_R(Rfun, p, ts, rs):
    ts = np.asarray(ts, dtype=np.float64)
    R_r = Rfun(rs); R_2r = Rfun(2 * rs); R_X = Rfun(ts); R_2 = Rfun(np.array([2.0]))[0]
    cS = np.concatenate([[0.0], np.cumsum(R_r)])
    cH = np.concatenate([[0.0], np.cumsum(R_2r)])
    nS = np.searchsorted(rs, ts, side="right")
    nH = np.searchsorted(rs, ts / 2, side="right")
    S = cS[nS] - nS * R_X
    H = 2 * (np.maximum(R_2 - R_X, 0) + (cH[nH] - nH * R_X))
    A = 1 - R_X
    return S, H, A

def direct_R(p, logL, ds, ht=None):
    ht = ht or HT(p)
    lp, _ = ht.logpsi(np.concatenate([[logL], logL - np.log(ds)]), chunk=600)
    return np.exp(lp[1:] - lp[0]), lp[0]

def run_case(p, L10, tau_lo=2.0, tau_hi=30.0, wide_hi=3000):
    t0 = time.time()
    logL = L10 * math.log(10)
    rs_all = primes_upto(int(max(tau_hi, min(p - 1, wide_hi)) * p) + 2)
    rs_all = rs_all[rs_all >= p].astype(np.float64)
    # ---- direct evaluation on [2, 30]
    rs = rs_all[rs_all <= tau_hi * p + 1]
    taus = np.linspace(tau_lo, tau_hi, 2801)
    ts = taus * p
    ht = HT(p)
    ds = np.concatenate([rs, 2 * rs, ts, [2.0]])
    Rd, l0 = direct_R(p, logL, ds, ht)
    nr = rs.size; nt = ts.size
    lut = dict(zip(ds.tolist(), Rd.tolist()))
    Rfun_direct = lambda d: np.array([lut[float(x)] for x in np.atleast_1d(d)])
    S, H, A = SH_from_R(Rfun_direct, p, ts, rs)
    frac = (S - H) / S
    EA = (S + A - H) / A
    i = int(np.argmax(frac)); j = int(np.argmax(EA))
    # golden-section refinement of frac around the grid maximum (frac is piecewise smooth in t)
    def frac_at(t):
        Rt, _ = direct_R(p, logL, np.array([t]), ht)
        lut2 = dict(lut); lut2[float(t)] = float(Rt[0])
        s, hh, aa = SH_from_R(lambda d: np.array([lut2[float(x)] for x in np.atleast_1d(d)]), p, [t], rs)
        return (s[0] - hh[0]) / s[0], s[0], hh[0], aa[0]
    lo = ts[max(i - 1, 0)]; hi = ts[min(i + 1, nt - 1)]
    gr = (math.sqrt(5) - 1) / 2
    c1 = hi - gr * (hi - lo); c2 = lo + gr * (hi - lo)
    f1 = frac_at(c1)[0]; f2 = frac_at(c2)[0]
    for _ in range(40):
        if f1 > f2:
            hi, c2, f2 = c2, c1, f1; c1 = hi - gr * (hi - lo); f1 = frac_at(c1)[0]
        else:
            lo, c1, f1 = c1, c2, f2; c2 = lo + gr * (hi - lo); f2 = frac_at(c2)[0]
    tstar = (lo + hi) / 2
    fstar, Sst, Hst, Ast = frac_at(tstar)
    if fstar < frac[i]:
        tstar, fstar, Sst, Hst, Ast = ts[i], frac[i], S[i], H[i], A[i]
    alphaL = ht.alpha(np.array([logL]))[0]
    log10S = (l0 + math.log(Sst)) / math.log(10)
    log10H = (l0 + math.log(Hst)) / math.log(10)
    log10PsiL = l0 / math.log(10)
    need = (math.log10(p) + L10 - math.log10(8)) / 3
    # ---- wide scan by interpolation
    wide = min(p - 1, wide_hi)
    Rint, l0i, _, _ = make_R(p, logL, 2.2 * wide * p)
    rsw = rs_all[rs_all <= wide * p + 1]
    tw = np.exp(np.linspace(math.log(1.0 * p), math.log(wide * p), 20001))
    Sw, Hw, Aw = SH_from_R(Rint, p, tw, rsw)
    # consistency of interpolation with direct values on [2,30]
    Sc, Hc, Ac = SH_from_R(Rint, p, ts, rs)
    interp_err = float(np.max(np.abs((Sc - Hc) / Sc - frac)))
    D = Sw - Hw
    pos = D > 0
    if pos.any():
        idx = np.nonzero(pos)[0]
        # contiguous runs
        runs = np.split(idx, np.nonzero(np.diff(idx) > 1)[0] + 1)
        runs_t = [(float(tw[r[0]] / p), float(tw[r[-1]] / p)) for r in runs]
        lt = np.log(tw)
        best = 0.0
        for r in runs:
            T1 = tw[r[0]]
            integral = np.trapezoid(D[r[0]:r[-1] + 1], lt[r[0]:r[-1] + 1]) if r.size > 1 else 0.0
            best = max(best, integral / (logL - math.log(T1)))
        Dmax = float(D.max()); tD = float(tw[int(np.argmax(D))] / p)
    else:
        runs_t = []; best = 0.0; Dmax = float(D.max()); tD = float(tw[int(np.argmax(D))] / p)
    out = dict(p=p, L="1e%d" % L10, alpha_L=round(alphaL, 5), log10PsiL=round(log10PsiL, 3),
               tau_star=round(tstar / p, 3), frac_star=round(fstar, 5), log10S=round(log10S, 3), log10H=round(log10H, 3),
               EA_at_tau_star=round((Sst + Ast - Hst) / Ast, 5),
               tau_EA_max=round(ts[j] / p, 3), EA_max=round(EA[j], 5), frac_at_EA_max=round(frac[j], 5),
               frac_at_tau2=round(frac[0], 5), frac_at_tau30=round(frac[-1], 5),
               instance_need_log10=round(need, 3), instance_ok=bool(log10S >= need),
               log10_n_minus_need=round(log10S - need, 3),
               deficient_tau_runs=[(round(a, 3), round(b, 3)) for a, b in runs_t],
               Dmax_over_S_star=round(Dmax / Sst, 5), tau_Dmax=round(tD, 3),
               weighted_loss_over_n=float("%.3g" % (best / Sst)), weighted_loss_over_D=float("%.3g" % (best / Dmax)),
               interp_check=float("%.2g" % interp_err), secs=round(time.time() - t0, 1))
    return out, (taus, frac, EA)

if __name__ == "__main__":
    cases = [(113, 60), (307, 80), (1009, 200), (10007, 800)]
    if len(sys.argv) > 1:
        cases = [tuple(int(v) for v in c.split(":")) for c in sys.argv[1:]]
    for p, L10 in cases:
        out, (taus, frac, EA) = run_case(p, L10)
        print(json.dumps(out), flush=True)
        prof = {f"{tt:.0f}": round(float(f), 4) for tt, f in zip(taus[::200], frac[::200])}
        print("#   frac profile over tau:", json.dumps(prof), flush=True)
