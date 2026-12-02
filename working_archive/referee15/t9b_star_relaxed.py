# Referee 15, test 9b: EVIDENCE ABOUT AN UNCLAIMED STATEMENT, and a check of a remark in the report.
# Remark: the proofs of Proposition F2 (a)-(d) use the order only through "every heavy prime precedes every
# light prime" (not the full condition "r before r' implies z_r >= z_r'").  Here the order is
#     heavy primes first, and inside each class by INCREASING prime
# which is allowed under the relaxed condition but in general not under the paper's condition.
# (1) F2 (a),(b) and the identities of (d) are re-verified literally for this order (they are claims of the
#     report, not of the paper);  (2) (star) is evaluated for every L <= Lmax.
import sys, time, random
import numpy as np
from multiprocessing import Pool
from common import primes_upto, z0, Lam
import t5_F2 as T5


def cores_relaxed(below, z, theta):
    W = [r for r in below if z[r] > 0]
    heavy = [r for r in W if z[r] > theta]
    light = [r for r in W if not z[r] > theta]
    order = heavy + light                       # each class by increasing prime
    pos = {r: i for i, r in enumerate(order)}
    cores = []
    for r in heavy:
        cores.append((r, tuple(order[:pos[r]]), {r: 1}))
    for i, r in enumerate(light):
        for r2 in light[i:]:
            if z[r] + z[r2] > theta:
                e = {r: 2} if r == r2 else {r: 1, r2: 1}
                cores.append((r * r2, tuple(order[:pos[r2]]), e))
    return order, cores


def profile(args):
    p, zl, theta, Lmax, label = args
    below = primes_upto(p - 1)
    z = dict(zip(below, zl))
    order, cores = cores_relaxed(below, z, theta)
    if not cores:
        return (label, p, 0, None, None, None, 0)
    X = Lmax
    ar = T5.Arith(p, X)
    w = np.zeros(X + 1, dtype=np.int64)
    for q in below:
        w += z[q] * ar.V[q]
    Larr = np.arange(Lmax + 1, dtype=np.int64)
    minsum = np.zeros(Lmax + 1, dtype=np.int64)
    Nsum = np.zeros(Lmax + 1, dtype=np.int64)
    cnt = np.zeros(X + 1, dtype=np.int16)
    tables = {}
    bad = 0
    for (n, Q, e) in cores:
        key = tuple(sorted(Q))
        if key not in tables:
            tables[key] = T5.lam_z0_tables(key, Lmax // 2)
        Zt, Lt = tables[key]
        idx = Larr // n
        minsum += np.minimum(Zt[idx], len(Q) + Lt[idx])
        Nsum += Zt[idx]
        m = np.ones(X + 1, dtype=bool)
        m[0] = False
        for r, er in e.items():
            m &= ar.V[r] >= er
        for s in Q:
            m &= (ar.V[s] - e.get(s, 0)) == 0
        cnt += m
    inU = cnt >= 1
    if int(cnt.max()) > 1:
        bad += 1                                              # (a) disjointness
    if np.any(inU & ~(w > theta)):
        bad += 1                                              # (a) weight
    counted = ar.rough_part_gt1 & (ar.om <= 2) & (w > theta)
    if np.any(counted & ~inU):
        bad += 1                                              # (b)
    notsrc = inU & (~ar.rough_part_gt1 | (ar.om >= 3))
    cumN = np.cumsum(notsrc.astype(np.int64))
    if not np.array_equal(Nsum, np.cumsum(inU.astype(np.int64))):
        bad += 1                                              # (c)/(d) N = #union
    if not np.array_equal(np.cumsum(counted.astype(np.int64)), Nsum - cumN):
        bad += 1
    slack = cumN[1:] - minsum[1:]
    nfail = int((slack < 0).sum())
    first = int(np.argmax(slack < 0)) + 1 if nfail else None
    nz = minsum[1:] > 0
    minratio = float((cumN[1:][nz] / minsum[1:][nz]).min()) if nz.any() else None
    return (label, p, nfail, first, (int(slack.min()), int(np.argmin(slack)) + 1), minratio, bad)


def main():
    t0 = time.time()
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    rng = random.Random(9092)
    U = 1000
    jobs = []
    plist = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 127, 151, 199]
    for p in plist:
        nb = len(primes_upto(p - 1))
        Lmax = 40000
        jobs.append((p, tuple([500 + i for i in range(nb)]), 900, Lmax, "F strict increasing light"))
        jobs.append((p, tuple([600 - i for i in range(nb)]), 900, Lmax, "G strict decreasing light"))
        jobs.append((p, tuple([600] * nb), 600, Lmax, "A equal light"))
        jobs.append((p, tuple([U] * nb), 0, Lmax, "B all heavy"))
        jobs.append((p, tuple([U if i < nb // 2 else 400 for i in range(nb)]), 700, Lmax, "C small heavy, large light"))
        jobs.append((p, tuple([400 if i < nb // 2 else U for i in range(nb)]), 700, Lmax, "D large heavy, small light"))
        for rep in range(14):
            zl = rng.sample(range(1, U + 1), nb)
            th = rng.choice([100, 200, 300, 400, 500, 600, 700, 800, 950])
            jobs.append((p, tuple(zl), th, Lmax, "E random strict"))
        for rep in range(6):
            zl = [rng.choice([0, 300, 400, 500, 600, 1000]) for _ in range(nb)]
            th = rng.choice([300, 500, 600, 900])
            jobs.append((p, tuple(zl), th, Lmax, "H random from few values"))
    print("instances:", len(jobs), " every L <= 40000; order = heavy first, then increasing prime", flush=True)
    summ = {}
    with Pool(nproc) as pool:
        for (label, p, nfail, first, mins, minratio, bad) in pool.imap_unordered(profile, jobs, chunksize=2):
            d = summ.setdefault(label, dict(n=0, nf=0, rows=[], bad=0, minratio=None))
            d["n"] += 1
            d["bad"] += bad
            if minratio is not None and (d["minratio"] is None or minratio < d["minratio"][0]):
                d["minratio"] = (minratio, p)
            if nfail:
                d["nf"] += 1
                d["rows"].append((p, first, nfail, mins))
    for label in sorted(summ):
        d = summ[label]
        print("  %-28s instances %3d  F2(a),(b),(d)-identity failures: %d   instances where (star) fails for some L: %d   smallest rhs/lhs: %s"
              % (label, d["n"], d["bad"], d["nf"], d["minratio"]))
        for row in sorted(d["rows"])[:20]:
            print("       p=%d: first failing L=%s, number of failing L=%d, (min slack, at L)=%s" % row)
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
