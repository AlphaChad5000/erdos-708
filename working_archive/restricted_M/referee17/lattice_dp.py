"""
Referee 17: an independent, (almost) exact check of the saddle-point model far beyond 64-bit range.

Psi_p(x) counts exponent vectors e (one coordinate per prime q < p) with sum e_q log q <= log x.
Replace log q by an integer multiple c_q of a step delta:
   c_q = floor(log q / delta)  ->  N_floor(K) >= Psi(x)   (K = floor(log x / delta)),
   c_q = ceil (log q / delta)  ->  N_ceil (K) <= Psi(x),
   c_q = round(log q / delta)  ->  central estimate.
N(K) = #{e : sum e_q c_q <= K} for all K <= K_max at once, by a dynamic programme: start from N = 1
(no primes), and for each prime q replace N(k) by sum_{j>=0} N(k - j c_q) (a strided cumulative sum).
Counts are kept in float64 (only ratios are used; relative rounding error ~1e-13).
Then S, H, A and frac are computed exactly as in the formula, with Psi(L/d) read off N, and compared
with the HT model at the same t.
"""
import sys, math, json, time
import numpy as np
from ht17 import primes_upto
from big_cases import SH_from_R, direct_R
from ht17 import HT

def lattice_N(p, logx_max, delta, mode):
    qs = [q for q in primes_upto(p - 1).tolist()]
    K = int(math.floor(logx_max / delta))
    N = np.ones(K + 1, dtype=np.float64)
    for q in qs:
        v = math.log(q) / delta
        c = {"floor": math.floor(v), "ceil": math.ceil(v), "round": int(round(v))}[mode]
        c = max(c, 1)
        nf = (K + 1) // c * c
        if nf > 0:
            blk = N[:nf].reshape(-1, c)
            np.cumsum(blk, axis=0, out=blk)
        if nf < K + 1:
            N[nf:] += N[nf - c:K + 1 - c]
    return N

def run(p, L10, delta, taus):
    logL = L10 * math.log(10)
    rs = primes_upto(int(max(taus) * p) + 2); rs = rs[rs >= p].astype(np.float64)
    ts = np.asarray(taus, dtype=np.float64) * p
    res = {}
    for mode in ("floor", "round", "ceil"):
        t0 = time.time()
        N = lattice_N(p, logL, delta, mode)
        K0 = int(math.floor(logL / delta))
        base = N[K0]
        def R(d):
            k = np.floor((logL - np.log(np.asarray(d, dtype=np.float64))) / delta).astype(np.int64)
            return N[k] / base
        S, H, A = SH_from_R(R, p, ts, rs)
        res[mode] = dict(frac=(S - H) / S, EA=(S + A - H) / A, log10S=(np.log(base) + np.log(S)) / math.log(10),
                         log10PsiL=math.log10(base), secs=time.time() - t0)
        del N
    # HT model at the same t
    ht = HT(p)
    ds = np.concatenate([rs, 2 * rs, ts, [2.0]])
    Rd, l0 = direct_R(p, logL, ds, ht)
    lut = dict(zip(ds.tolist(), Rd.tolist()))
    S, H, A = SH_from_R(lambda d: np.array([lut[float(x)] for x in np.atleast_1d(d)]), p, ts, rs)
    res["ht"] = dict(frac=(S - H) / S, EA=(S + A - H) / A, log10S=(l0 + np.log(S)) / math.log(10), log10PsiL=l0 / math.log(10))
    for i, tau in enumerate(taus):
        rec = dict(p=p, L="10^%g" % L10, delta=delta, tau=tau)
        for m in ("floor", "round", "ceil", "ht"):
            rec["frac_" + m] = round(float(res[m]["frac"][i]), 6)
        for m in ("round", "ht"):
            rec["EA_" + m] = round(float(res[m]["EA"][i]), 6)
            rec["log10S_" + m] = round(float(res[m]["log10S"][i]), 4)
        rec["dfrac_ht_minus_round"] = float("%.3g" % (res["ht"]["frac"][i] - res["round"]["frac"][i]))
        print(json.dumps(rec), flush=True)
    print(json.dumps({"p": p, "L": "10^%g" % L10, "log10PsiL": {m: round(res[m]["log10PsiL"], 5) for m in res},
                      "secs": {m: round(res[m].get("secs", 0), 1) for m in ("floor", "round", "ceil")}}), flush=True)

if __name__ == "__main__":
    p = int(sys.argv[1]); L10 = float(sys.argv[2]); delta = float(sys.argv[3])
    taus = [float(v) for v in sys.argv[4].split(",")]
    run(p, L10, delta, taus)
