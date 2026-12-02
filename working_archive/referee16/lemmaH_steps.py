"""Lemma H, Steps 1, 3 and 4, prime by prime, with the explicit injection of Step 3.

For a sorted set H of primes, p = next prime after max H, and L:
  Step 1:  sum_a z0(l_a; Q_a) == #{u <= L : H-div}                (identity)
  Step 3:  for each a in H with l_a >= 1:
             Lambda(l_a; Q_a) <= U(l_a; Q_a)                       ([C4], as a check of my code)
             m_a = min(z0, n_a + Lambda) <= min(z0, n_a) + U       (min inequality)
             min(z0, n_a) + U <= #{k <= L : P+(k) = a}             (the per-prime claim)
           and the explicit list of numbers of kinds (i), (ii) is built and checked:
             count = min(z0,n_a)+U, all distinct, all <= L, all with P+(k) = a, v_a(k) = 1,
             kind (i) has <= 1 prime of H in k/a, kind (ii) has >= 2.
  Step 4:  sum_a z0 - sum_a m_a >= #{u <= L : H-div, P+(u) >= p}.
Also logged: the tightest ratio (min(z0,n_a)+U)/#{P+(k)=a}, and the total slack of Step 3.
usage: python lemmaH_steps.py MODE   (MODE in: small, random, bands, big)
"""
import sys, time, random
import numpy as np
from common16 import (spf_sieve, primes_upto, next_prime, Segments, make_lambda, enum_D,
                      Pplus_array_fast)

mode = sys.argv[1]
LOG = open(f"lemmaH_steps_{mode}.log", "w")


def log(*a):
    s = " ".join(str(v) for v in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


LMAXG = {"small": 3000, "random": 200000, "bands": 300000, "big": 1000000}[mode]
spf = spf_sieve(LMAXG + 10)
PP = Pplus_array_fast(LMAXG + 10, None)
allp = primes_upto(LMAXG + 10)


def factors(n):
    out = []
    while n > 1:
        q = int(spf[n])
        out.append(q)
        n //= q
    return out


stats = dict(instances=0, primes_a=0, images=0, fail=0, lam_gt_u=0, step1_bad=0,
             step4_fail=0, tight_ratio=0.0, tight_case=None, step3_equal=0, total_m=0, total_cnt=0)


def check(H, L, build=True):
    H = sorted(H)
    p = next_prime(H[-1])
    seg = Segments(H, L)
    Lam = make_lambda(seg)
    Hset = set(H)
    stats["instances"] += 1
    # counts of P+(k) = a for k <= L
    sum_z0 = 0
    sum_m = 0
    for ia, a in enumerate(H):
        l = L // a
        z0 = seg.z0(l, ia)
        sum_z0 += z0
        if l < 1:
            continue
        stats["primes_a"] += 1
        lam = Lam(l, ia)
        Dlist = enum_D(l, ia, H)
        Uv = sum(min(i, seg.z0(l // prod, i)) for (i, prod, D) in Dlist)
        if lam > Uv:
            stats["lam_gt_u"] += 1
            log("Lambda > U", H, L, a, lam, Uv)
        m_a = min(z0, ia + lam)
        sum_m += m_a
        bound = min(z0, ia) + Uv
        if m_a > bound:
            stats["fail"] += 1
            log("min-inequality FAIL", H, L, a)
        cnt = int((PP[1:L + 1] == a).sum())
        stats["total_m"] += bound
        stats["total_cnt"] += cnt
        if bound > cnt:
            stats["fail"] += 1
            log("STEP3 per-prime FAIL", H, L, a, bound, cnt)
        if bound == cnt and bound > 0:
            stats["step3_equal"] += 1
        if cnt > 0 and bound / cnt > stats["tight_ratio"]:
            stats["tight_ratio"] = bound / cnt
            stats["tight_case"] = (tuple(H) if len(H) <= 12 else f"{len(H)} primes {H[0]}..{H[-1]}", L, a, bound, cnt)
        if not build:
            continue
        # explicit injection
        imgs = []
        # kind (i): V_a = {v <= l : all prime factors < a, at most one prime of H divides v}
        need = min(z0, ia)
        got = 0
        v = 1
        while got < need and v <= l:
            fs = factors(v)
            if all(f < a for f in fs) and len(set(fs) & Hset) <= 1:
                imgs.append((a * v, 1))
                got += 1
            v += 1
        if got < need:
            stats["fail"] += 1
            log("V_a too small", H, L, a, got, need)
        # kind (ii)
        for (i, prod, D) in Dlist:
            LD = l // prod
            mD = min(i, seg.z0(LD, i))
            rD = D[0]
            got = 0
            v = 1
            while got < mD and v <= LD:
                fs = factors(v)
                if all(f < rD for f in fs) and len(set(fs) & set(H[:ia])) <= 1:
                    imgs.append((a * prod * v, 2))
                    got += 1
                v += 1
            if got < mD:
                stats["fail"] += 1
                log("V(D) too small", H, L, a, D, got, mD)
        ks = [k for k, _ in imgs]
        if len(ks) != bound or len(set(ks)) != len(ks):
            stats["fail"] += 1
            log("injection count/distinctness FAIL", H, L, a, len(ks), len(set(ks)), bound)
        for k, kind in imgs:
            fs = factors(k)
            if k > L or fs[-1] != a or fs.count(a) != 1:
                stats["fail"] += 1
                log("image FAIL", H, L, a, k, kind)
                break
            nh = len(set(fs[:-1]) & Hset)
            if (kind == 1 and nh > 1) or (kind == 2 and nh < 2):
                stats["fail"] += 1
                log("kind FAIL", H, L, a, k, kind)
                break
        stats["images"] += len(ks)
    # Step 1 identity
    u = np.arange(1, L + 1)
    hd = np.zeros(L, dtype=bool)
    for q in H:
        hd |= (u % q == 0)
    if int(hd.sum()) != sum_z0:
        stats["step1_bad"] += 1
        log("STEP1 identity FAIL", H, L)
    rhs = int((hd & (PP[1:L + 1] >= p)).sum())
    if sum_z0 - sum_m < rhs:
        stats["step4_fail"] += 1
        log("STEP4 FAIL", H, L, sum_z0 - sum_m, rhs)


t0 = time.time()
rng = random.Random(16)
if mode == "small":
    # all nonempty H subset of primes < 32, |H| <= 6, every L <= 400, explicit injection
    cand = [q for q in allp if q < 32]
    import itertools
    cnt = 0
    for r in range(1, 7):
        for H in itertools.combinations(cand, r):
            for L in range(1, 401):
                check(list(H), L, build=True)
            cnt += 1
    log("sets:", cnt)
elif mode == "random":
    for it in range(3000):
        k = rng.randint(1, 25)
        pool = [q for q in allp if q < rng.choice([30, 60, 100, 200, 400])]
        k = min(k, len(pool))
        H = rng.sample(pool, k)
        L = rng.choice([rng.randint(1, 2000), rng.randint(1, 20000), rng.randint(1, 200000)])
        check(H, L, build=(L <= 20000))
elif mode == "bands":
    # all primes in (lo, hi], and initial segments, at a range of L
    for (lo, hi) in [(0, 30), (0, 50), (0, 100), (2, 50), (4, 60), (10, 40), (10, 100), (20, 60),
                     (30, 100), (50, 150), (100, 200), (0, 200), (6, 30), (0, 13)]:
        H = [q for q in allp if lo < q <= hi]
        for L in [10, 50, 100, 300, 1000, 3000, 10000, 30000, 100000, 300000]:
            check(H, L, build=(L <= 30000))
elif mode == "big":
    for H in [[q for q in allp if q < 30], [q for q in allp if q < 60], [q for q in allp if 2 < q < 50],
              [q for q in allp if q < 120]]:
        for L in [200000, 500000, 1000000]:
            check(H, L, build=False)
log("stats:", stats)
log(f"time {time.time() - t0:.1f}s")
LOG.close()
