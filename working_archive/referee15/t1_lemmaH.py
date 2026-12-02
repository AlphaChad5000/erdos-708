# Referee 15, test 1: Lemma H on EVERY window position (one full period prod(H)).
# For each set H of primes and each L in 1..Lmax:
#   minwin(L) = min over x in [0, prod H) of #{c in {x+1..x+L} : some prime of H divides c}
# compared with
#   R_stated(L)  = #{u<=L : H | u somewhere, u has a prime factor >= p}, p = next prime after max H
#                  (the strongest instance of the stated lemma for this H)
#   R_step4(L)   = #{u<=L: H-div} - #{k<=L : P+(k) in H}          (first display of Step 4)
#   R_step2(L)   = #{u<=L: H-div} - sum_a m_a                     (Steps 1+2, with Lambda from recursion)
# Checked: minwin >= R_step2 >= R_step4 >= R_stated.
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
    n = per + Lmax + 1
    ind = np.zeros(n, dtype=np.int8)       # ind[c] for c = 0..per+Lmax
    for h in H:
        ind[::h] = 1
    cs = np.zeros(n + 1, dtype=np.int32)   # cs[t] = #{c in [0, t-1]}  -> count of c in {x+1..x+L} = cs[x+L+1]-cs[x+1]
    np.cumsum(ind, out=cs[1:])
    p = next_prime(H[-1])
    # arithmetic data for u <= Lmax
    spf = spf_sieve(Lmax)
    Hset = set(H)
    hdiv = np.zeros(Lmax + 1, dtype=np.int64)
    for h in H:
        hdiv[h::h] = 1
    hdiv[0] = 0
    gpf = np.zeros(Lmax + 1, dtype=np.int64)
    for u in range(2, Lmax + 1):
        v = u
        g = 1
        while v > 1:
            g = max(g, int(spf[v]))
            v //= int(spf[v])
        gpf[u] = g
    big = (gpf >= p).astype(np.int64)
    gpfH = np.array([1 if int(g) in Hset else 0 for g in gpf], dtype=np.int64)
    c_hdiv = np.cumsum(hdiv)
    c_stated = np.cumsum(hdiv * big)
    c_gpfH = np.cumsum(gpfH)
    worst = None   # (slack_stated, L)
    eq_stated = 0
    worst2 = None
    eq2 = 0
    bad = []
    for L in range(1, Lmax + 1):
        mw = int((cs[L + 1:L + 1 + per] - cs[1:1 + per]).min())
        R_st = int(c_stated[L])
        R4 = int(c_hdiv[L] - c_gpfH[L])
        sm = 0
        for i, a in enumerate(H):
            la = L // a
            if la >= 1:
                Qa = H[:i]
                sm += min(z0(la, Qa), i + Lam(la, Qa))
        R2 = int(c_hdiv[L]) - sm
        if not (mw >= R2 >= R4 >= R_st):
            bad.append((L, mw, R2, R4, R_st))
        s = mw - R_st
        if worst is None or s < worst[0]:
            worst = (s, L)
        if s == 0 and R_st > 0:
            eq_stated += 1
        s2 = mw - R2
        if worst2 is None or s2 < worst2[0]:
            worst2 = (s2, L)
        if s2 == 0:
            eq2 += 1
    return (H, per, Lmax, worst, eq_stated, worst2, eq2, bad)


def main():
    t0 = time.time()
    random.seed(15)
    jobs = []
    seen = set()
    # (a) every nonempty subset of the primes up to 37 with product <= 3e7
    pr = primes_upto(37)
    for k in range(1, len(pr) + 1):
        for H in itertools.combinations(pr, k):
            per = 1
            for h in H:
                per *= h
            if per <= 3 * 10 ** 7:
                Lmax = 700 if per <= 10 ** 6 else (300 if per <= 10 ** 7 else 150)
                jobs.append((H, Lmax))
                seen.add(H)
    na = len(jobs)
    # (b) random sets of primes below 400 (so primes larger than L occur), product <= 3e7
    pr2 = primes_upto(400)
    tries = 0
    while len(jobs) < na + 600 and tries < 10 ** 6:
        tries += 1
        k = random.choice([1, 2, 2, 3, 3, 3, 4, 4, 5])
        H = tuple(sorted(random.sample(pr2, k)))
        per = 1
        for h in H:
            per *= h
        if per <= 3 * 10 ** 7 and H not in seen:
            seen.add(H)
            Lmax = 700 if per <= 10 ** 6 else (300 if per <= 10 ** 7 else 150)
            jobs.append((H, Lmax))
    jobs.sort(key=lambda j: -np.prod([float(h) for h in j[0]]))
    print("jobs:", len(jobs), "(all subsets part:", na, ")", flush=True)
    tot_pairs = 0
    tot_windows = 0
    g_worst = None
    g_worst2 = None
    n_eq = 0
    n_eq2 = 0
    nbad = 0
    with Pool(18) as pool:
        for (H, per, Lmax, worst, eqs, worst2, eq2, bad) in pool.imap_unordered(analyse, jobs, chunksize=1):
            tot_pairs += Lmax
            tot_windows += per * Lmax
            n_eq += eqs
            n_eq2 += eq2
            if bad:
                nbad += len(bad)
                print("VIOLATION", H, bad[:5], flush=True)
            if g_worst is None or worst[0] < g_worst[0]:
                g_worst = (worst[0], worst[1], H)
            if g_worst2 is None or worst2[0] < g_worst2[0]:
                g_worst2 = (worst2[0], worst2[1], H)
    print("pairs (H,L):", tot_pairs, " window positions:", tot_windows)
    print("violations:", nbad)
    print("smallest minwin - R_stated:", g_worst, " #pairs (H,L) with equality and R_stated>0:", n_eq)
    print("smallest minwin - R_step2 :", g_worst2, " #pairs with equality:", n_eq2)
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
