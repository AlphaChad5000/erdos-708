"""
Referee 17: rigorous two-sided bounds (up to float64 rounding, padded by a factor 1 +- 1e-9) for the
large instances, from the lattice-point dynamic programme of lattice_dp.py.

  Psi(x) in [ N_ceil(K_lo(x)) (1 - eps),  N_floor(K_up(x)) (1 + eps) ],
  K_lo/K_up = floor(log x / delta -/+ 1e-4),  c_q = floor(log q/delta - 1e-6) resp. ceil(log q/delta + 1e-6).
  t is an integer, X = floor(L/t) (Psi(floor(y)) = Psi(y)), L = 10^k (p-smooth, so L is not a source).
  S_lo = sum_r (Psi_lo(L/r) - Psi_up(X))^+,  S_up = sum_r (Psi_up(L/r) - Psi_lo(X))^+,
  H_up = 2[(Psi_up(L/2) - Psi_lo(X))^+ + sum_r (Psi_up(L/(2r)) - Psi_lo(X))^+] + 1   (a, a' <= L/2),
  certified if S_lo > H_up;
  instance: n = S + 1 > (pL/8)^(1/3) checked with S_lo.
Note: (S-H)/S = 1 - H/S is increasing in S and decreasing in H, so frac >= 1 - H_up/S_lo.
"""
import sys, math, json, time
import numpy as np
from ht17 import primes_upto

EPS = 1e-9

def lattice_N(qs, K, delta, mode):
    N = np.ones(K + 1, dtype=np.float64)
    for q in qs:
        v = math.log(q) / delta
        c = math.floor(v - 1e-6) if mode == "floor" else math.ceil(v + 1e-6)
        nf = (K + 1) // c * c
        if nf > 0:
            blk = N[:nf].reshape(-1, c)
            np.cumsum(blk, axis=0, out=blk)
        if nf < K + 1:
            N[nf:] += N[nf - c:K + 1 - c]
    return N

def cert(p, L10, delta, t):
    t0 = time.time()
    logL = L10 * math.log(10)
    qs = primes_upto(p - 1).tolist()
    rs = primes_upto(t + 2); rs = rs[(rs >= p) & (rs <= t)].astype(np.float64)
    X_log = logL - math.log(t)          # Psi(floor(L/t)) = Psi(L/t)
    args = {"L/r": logL - np.log(rs), "L/2r": logL - math.log(2) - np.log(rs),
            "X": np.array([X_log]), "L/2": np.array([logL - math.log(2)]), "L": np.array([logL])}
    K = int(math.floor(logL / delta + 1e-4))
    vals = {}
    for mode in ("floor", "ceil"):
        N = lattice_N(qs, K, delta, mode)
        for k, lx in args.items():
            if mode == "floor":
                idx = np.minimum(np.floor(lx / delta + 1e-4).astype(np.int64), K)
                vals[("up", k)] = N[idx] * (1 + EPS)
            else:
                idx = np.floor(lx / delta - 1e-4).astype(np.int64)
                vals[("lo", k)] = N[idx] * (1 - EPS)
        del N
    PXu, PXl = vals[("up", "X")][0], vals[("lo", "X")][0]
    S_lo = np.maximum(vals[("lo", "L/r")] - PXu, 0).sum()
    S_up = np.maximum(vals[("up", "L/r")] - PXl, 0).sum()
    H_up = 2 * (max(vals[("up", "L/2")][0] - PXl, 0) + np.maximum(vals[("up", "L/2r")] - PXl, 0).sum()) + 1
    need = (math.log10(p) + L10 - math.log10(8)) / 3
    rec = dict(p=p, L="1e%d" % L10, t=t, tau=round(t / p, 4), delta=delta,
               log10PsiL_bracket=[round(math.log10(vals[("lo", "L")][0]), 6), round(math.log10(vals[("up", "L")][0]), 6)],
               log10S_bracket=[round(math.log10(S_lo), 5), round(math.log10(S_up), 5)],
               log10H_up=round(math.log10(H_up), 5),
               certified_S_gt_H=bool(S_lo > H_up), frac_lower_bound=round(1 - H_up / S_lo, 5),
               instance_need_log10=round(need, 4), instance_ok_with_S_lo=bool(math.log10(S_lo) > need),
               secs=round(time.time() - t0, 1))
    print(json.dumps(rec), flush=True)

if __name__ == "__main__":
    p = int(sys.argv[1]); L10 = int(sys.argv[2]); delta = float(sys.argv[3]); t = int(sys.argv[4])
    cert(p, L10, delta, t)
