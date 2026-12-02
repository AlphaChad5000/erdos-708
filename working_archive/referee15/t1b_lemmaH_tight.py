# Referee 15, test 1b: Lemma H on every window position again (independent, faster implementation with
# running counts), this time recording how tight the inequality is when its right side is positive.
#   minwin(L)   = min over x in [0, prod H) of #{c in {x+1..x+L} : some prime of H divides c}
#   R_stated(L) = #{u<=L : some prime of H divides u, u has a prime factor >= p},  p = next prime after max H
#   R_step4(L)  = #{u<=L : H-div} - #{k<=L : P+(k) in H}   ( = #{u<=L: H-div and P+(u) not in H} )
#   R_step2(L)  = #{u<=L : H-div} - sum_a m_a
# Also p = a later prime (weaker statement) is implied; and H may contain primes larger than L.
import sys, time, itertools, random
import numpy as np
from multiprocessing import Pool
from common import primes_upto, z0, Lam, next_prime, spf_sieve


def analyse(args):
    H, Lmax = args
    H = tuple(sorted(H))
    per = 1
    for h in H:
        per *= h
    ind = np.zeros(per + Lmax + 1, dtype=np.int8)
    for h in H:
        ind[::h] = 1
    p = next_prime(H[-1])
    spf = spf_sieve(Lmax)
    Hset = set(H)
    hdiv = np.zeros(Lmax + 1, dtype=np.int64)
    for h in H:
        hdiv[h::h] = 1
    hdiv[0] = 0
    gpf = np.ones(Lmax + 1, dtype=np.int64)
    for u in range(2, Lmax + 1):
        q = u // int(spf[u])
        gpf[u] = max(int(spf[u]), int(gpf[q])) if q > 1 else int(spf[u])
    c_hdiv = np.cumsum(hdiv)
    c_stated = np.cumsum(hdiv * (gpf >= p))
    gpfH = np.array([1 if int(g) in Hset else 0 for g in gpf], dtype=np.int64)
    gpfH[0] = 0
    c_gpfH = np.cumsum(gpfH)
    cnt = np.zeros(per, dtype=np.int16)
    res = dict(H=H, per=per, Lmax=Lmax, bad=[], n_pos=0, min_slack_pos=None, min_ratio_pos=None,
               eq_stated=0, eq4=0, eq2=0, min_slack4=None)
    for L in range(1, Lmax + 1):
        cnt += ind[L:L + per]
        mw = int(cnt.min())
        R_st = int(c_stated[L])
        R4 = int(c_hdiv[L] - c_gpfH[L])
        sm = 0
        for i, a in enumerate(H):
            la = L // a
            if la >= 1:
                sm += min(z0(la, H[:i]), i + Lam(la, H[:i]))
        R2 = int(c_hdiv[L]) - sm
        if not (mw >= R2 >= R4 >= R_st):
            res["bad"].append((L, mw, R2, R4, R_st))
        if mw == R2:
            res["eq2"] += 1
        if R4 > 0:
            if mw == R4:
                res["eq4"] += 1
            if res["min_slack4"] is None or mw - R4 < res["min_slack4"][0]:
                res["min_slack4"] = (mw - R4, L, mw, R4)
        if R_st > 0:
            res["n_pos"] += 1
            if mw == R_st:
                res["eq_stated"] += 1
            if res["min_slack_pos"] is None or mw - R_st < res["min_slack_pos"][0]:
                res["min_slack_pos"] = (mw - R_st, L, mw, R_st)
            if res["min_ratio_pos"] is None or mw / R_st < res["min_ratio_pos"][0]:
                res["min_ratio_pos"] = (mw / R_st, L, mw, R_st)
    return res


def main():
    t0 = time.time()
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    random.seed(151)
    jobs = []
    seen = set()
    pr = primes_upto(43)
    for k in range(1, len(pr) + 1):
        for H in itertools.combinations(pr, k):
            per = 1
            for h in H:
                per *= h
            if per <= 3 * 10 ** 6:
                jobs.append((H, 1200 if per <= 10 ** 5 else 800))
                seen.add(H)
    na = len(jobs)
    pr2 = primes_upto(600)
    tries = 0
    while len(jobs) < na + 500 and tries < 10 ** 6:
        tries += 1
        k = random.choice([1, 2, 2, 3, 3, 4])
        H = tuple(sorted(random.sample(pr2, k)))
        per = 1
        for h in H:
            per *= h
        if per <= 3 * 10 ** 6 and H not in seen:
            seen.add(H)
            jobs.append((H, 1200 if per <= 10 ** 5 else 800))
    print("sets H:", len(jobs), "(all subsets of primes<=43 with product<=3e6:", na, ")", flush=True)
    agg = dict(pairs=0, windows=0, bad=0, n_pos=0, eq_stated=0, eq4=0, eq2=0)
    ms = None; mr = None; m4 = None
    with Pool(nproc) as pool:
        for r in pool.imap_unordered(analyse, sorted(jobs, key=lambda j: -np.prod([float(h) for h in j[0]])), chunksize=4):
            agg["pairs"] += r["Lmax"]; agg["windows"] += r["per"] * r["Lmax"]
            agg["bad"] += len(r["bad"])
            if r["bad"]:
                print("VIOLATION", r["H"], r["bad"][:5], flush=True)
            for k in ("n_pos", "eq_stated", "eq4", "eq2"):
                agg[k] += r[k]
            if r["min_slack_pos"] is not None and (ms is None or r["min_slack_pos"][0] < ms[0]):
                ms = r["min_slack_pos"] + (r["H"],)
            if r["min_ratio_pos"] is not None and (mr is None or r["min_ratio_pos"][0] < mr[0]):
                mr = r["min_ratio_pos"] + (r["H"],)
            if r["min_slack4"] is not None and (m4 is None or r["min_slack4"][0] < m4[0]):
                m4 = r["min_slack4"] + (r["H"],)
    print("pairs (H,L):", agg["pairs"], " window positions:", agg["windows"], " violations:", agg["bad"])
    print("pairs with R_stated>0:", agg["n_pos"], " equality minwin=R_stated there:", agg["eq_stated"])
    print("  smallest minwin-R_stated with R_stated>0: (slack, L, minwin, R_stated, H)", ms)
    print("  smallest minwin/R_stated with R_stated>0:", mr)
    print("equality minwin = R_step4 with R_step4>0:", agg["eq4"], " smallest slack there:", m4)
    print("equality minwin = R_step2 (bound of Steps 1+2):", agg["eq2"])
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
