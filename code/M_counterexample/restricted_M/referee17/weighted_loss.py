"""
Referee 17: how much does the per-group failure cost in the per-group *weighted* inequality
(Step 3 of Theorem G for one fixed weight), as opposed to the injection (Hall for every up-set)?

For the group (p, 1) and a weight with z_q = kappa*log q (q < p), the step-3 difference is
  int_0^{z_p} [ host(X_theta) - src_T(X_theta) ] dtheta,   X_theta = exp((1 - theta)/kappa),
host(X) = #{b in J : m_p(b) > X},  src_T(X) = #{c in T : m_p(c) > X}.
For A built from the up-set at t_A (T = all sources with m_p > L/t_A, n = |T| = S(t_A)),
src_T(L/T') = min(S(T'), S(t_A)) and host(L/T') = H(T').  Changing variable to log T',
  loss <= max over kappa, z_p of  kappa * int (min(S, n) - H)(T') dlog T'  over a window of
  log-length z_p/kappa ending at log T' = log L - 1/kappa;
the best window is the deficient interval [T1, T2] itself, with kappa = 1/log(L/T1), so
  loss/n <= W_A/n := int_{T1}^{T2} (min(S, n) - H)^+ dlog T' / (n log(L/T1))  <=  log(T2/T1)/log(L/T1).
This script evaluates W_A/n (for t_A = the frac-maximising t and for the worst t_A) with the HT model.
"""
import sys, math, json, time
import numpy as np
from ht17 import HT, primes_upto
from big_cases import SH_from_R

def run(p, logL, tau_wide, h=4e-4, label=""):
    t0 = time.time()
    ht = HT(p)
    g = np.unique(np.concatenate([np.arange(0, math.log(2) + h, h),
                                  np.arange(math.log(p) - 0.05, math.log(2.05 * tau_wide * p) + h, h)]))
    lp, al = ht.logpsi(logL - g, chunk=400)
    lr = lp - lp[0]
    R = lambda d: np.exp(np.interp(np.log(d), g, lr))
    rs = primes_upto(int(tau_wide * p) + 2); rs = rs[rs >= p].astype(np.float64)
    tw = np.exp(np.linspace(math.log(1.0 * p), math.log(tau_wide * p), 12001))
    S, H, A = SH_from_R(R, p, tw, rs)
    D = S - H
    lt = np.log(tw)
    pos = np.nonzero(D > 0)[0]
    if pos.size == 0:
        return dict(p=p, label=label, deficient=False)
    i1, i2 = pos[0], pos[-1]
    contiguous = bool(np.all(D[i1:i2 + 1] > 0))
    T1, T2 = tw[i1], tw[i2]
    frac = np.where(S > 0, D / np.maximum(S, 1e-300), -np.inf)
    k = int(np.argmax(frac))
    def WA(kk):
        n = S[kk]
        integrand = np.maximum(np.minimum(S, n) - H, 0.0)
        return np.trapezoid(integrand, lt) / (n * (logL - math.log(T1)))
    wa_star = WA(k)
    wa_worst = max(WA(kk) for kk in range(i1, i2 + 1, max(1, (i2 - i1) // 400)))
    rec = dict(p=p, label=label, log10L=round(logL / math.log(10), 2), alpha_L=round(float(al[0]), 4),
               deficient_tau=[round(T1 / p, 3), round(T2 / p, 3)], contiguous=contiguous,
               tau_wide_limit=tau_wide, hits_limit=bool(i2 == tw.size - 1),
               frac_star=round(float(frac[k]), 4), tau_star=round(tw[k] / p, 3),
               WA_over_n_at_tau_star=float("%.3g" % wa_star), WA_over_n_worst_tA=float("%.3g" % wa_worst),
               simple_bound_log_ratio=float("%.3g" % (math.log(T2 / T1) / (logL - math.log(T1)))),
               secs=round(time.time() - t0, 1))
    return rec

if __name__ == "__main__":
    # the four cases of the claim
    for p, L10 in [(113, 60), (307, 80), (1009, 200), (10007, 800)]:
        print(json.dumps(run(p, L10 * math.log(10), min(p - 1, 3000), label="claim case")), flush=True)
    # fixed alpha = 1/3, growing p
    for p in [1009, 10007, 100003]:
        ht = HT(p)
        f1, _, _ = ht._phis(np.array([1 / 3]))
        print(json.dumps(run(p, float(f1[0]), min(p - 1, 3000), label="alpha=1/3")), flush=True)
