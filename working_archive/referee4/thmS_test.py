# Referee test of Theorem S (no Hall violator X with |X|<=14) on the true graph.
#  mode full  : max matching of the whole set {2..M} into I (stronger than Theorem S)
#  mode lowdeg: any violator X with |X|<=14 has |N(X)|<=13, hence every k in X has degree<=13,
#               hence (independently of the proof) floor(M p/k) <= 13 for all p | k, so k is
#               13-smooth and k >= M p /14.  D = all such k with true degree <= 13.
#               We run a real max matching on D; "saturated" => Theorem S holds in that window.
#               This works for huge M.
# usage: python thmS_test.py <mode> <seed> [nproc]
import sys, random, time
from multiprocessing import Pool
from reflib import *

def centred(M, rng, B):
    N = 1
    for p in range(2, B + 1):
        if is_prime(p):
            e = 0
            while p ** (e + 1) <= M:
                e += 1
            e += rng.choice([0, 0, 1, 2])
            N *= p ** e
    j = rng.choice([1, M, M // 2, rng.randrange(1, M + 1)])
    u = rng.choice([1, 1, rng.randrange(1, 1000)])
    return N * u - j

def job_full(args):
    M, seed = args
    rng = random.Random(seed)
    xs = [("zero", 0)] + [("random", rng.randrange(10**15)) for _ in range(2)]
    for B in (3, 5, 7, 11, 13, 17, 31, min(M // 2, 97), M // 2):
        xs.append((f"centred", centred(M, rng, max(B, 2))))
    out = []
    elems = [k for k in range(2, M + 1)]
    for lab, x in xs:
        d, viol = match_set(elems, x, M)
        out.append((M, lab, x, d, viol))
    return out

def candidates(M, sm13):
    """k<=M, 13-smooth, floor(M p/k) <= 13 for all p | k (necessary for degree <= 13)"""
    out = []
    for k in sm13:
        if k > M:
            break
        if 14 * k <= M:      # then floor(M p/k) >= 14 for every p
            continue
        pf = [p for p in (2, 3, 5, 7, 11, 13) if k % p == 0]
        if any((M * p) // k > 13 for p in pf):
            continue
        out.append((k, pf))
    return out

def lowdeg_set(M, x, cand):
    """all k<=M with true degree <= 13 in window x+1..x+M (must be 13-smooth)"""
    D = []
    nb = []
    for k, pf in cand:
        s = set()
        for p in pf:
            d = k // p
            f = ((x + d) // d) * d
            s.update(range(f, x + M + 1, d))
        if len(s) <= 13:
            D.append(k)
            nb.append(s)
    return D, nb

def job_lowdeg(args):
    M, seed = args
    rng = random.Random(seed)
    sm13 = smooth_numbers([2, 3, 5, 7, 11, 13], M)
    cand = candidates(M, sm13)
    xs = [("zero", 0)] + [("random", rng.randrange(10**18)) for _ in range(3)]
    for B in (2, 3, 5, 7, 11, 13, 13, 13, 17):
        xs.append(("centred", centred(M, rng, B)))
    # windows built so that a facet d = k/p (k near M) has exactly p multiples sitting at
    # cofactors j0..j0+p-1 chosen with many small prime factors
    top = [k for k in sm13 if 14 * k > M]
    for _ in range(12):
        k = rng.choice(top)
        p = rng.choice([q for q in (2, 3, 5, 7, 11, 13) if k % q == 0])
        d = k // p
        r = M // d
        j0 = rng.choice([1, 2, 114, 2 + 2310 * rng.randrange(1, 10**6), rng.randrange(1, 10**6),
                         30030 * rng.randrange(1, 10**6) - rng.randrange(0, r + 1)])
        if j0 < 1:
            j0 = 1
        s = M - r * d
        t = rng.randrange(s, d) if rng.random() < 0.7 else (rng.randrange(0, s) if s > 0 else 0)
        xs.append(("facet", d * j0 - t - 1))
    out = []
    for lab, x in xs:
        D, nb = lowdeg_set(M, x, cand)
        # compress right side
        ids = {}
        adj = []
        for s in nb:
            a = []
            for b in sorted(s):
                if b not in ids:
                    ids[b] = len(ids)
                a.append(ids[b])
            adj.append(a)
        mL, mR = hopcroft_karp(adj, len(ids))
        d = sum(1 for v in mL if v < 0)
        viol = None
        if d:
            S, N = hall_certificate(adj, mL, mR)
            viol = ([D[u] for u in S], len(N))
        out.append((M, lab, x, d, viol, len(D), sum(1 for k in D if k % 13 == 0)))
    return out

if __name__ == "__main__":
    mode = sys.argv[1]
    seed = int(sys.argv[2])
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    rng = random.Random(seed)
    t0 = time.time()
    if mode == "full":
        Ms = sorted(set(list(range(34, 400)) + [rng.randrange(400, 3001) for _ in range(150)]
                        + [1024, 2048, 2187, 2401, 2520, 2310, 3000]))
        jobs = [(M, rng.randrange(10**9)) for M in Ms]
        n = 0; bad = 0; labs = {}
        with Pool(nproc) as pool:
            for res in pool.imap_unordered(job_full, jobs):
                for (M, lab, x, d, viol) in res:
                    n += 1; labs[lab] = labs.get(lab, 0) + 1
                    if d:
                        bad += 1
                        if bad <= 10:
                            print("DEFICIENT", M, lab, x, d, "violator size", len(viol[0]), "N size", len(viol[1]), viol[0][:30], flush=True)
        print(f"mode=full seed={seed}: #M={len(Ms)} max M={max(Ms)} windows={n} {labs} deficient={bad} time={time.time()-t0:.0f}s")
    else:
        Ms = []
        for _ in range(int(sys.argv[4]) if len(sys.argv) > 4 else 400):
            e = rng.uniform(1.2, 12)
            M = int(10 ** e)
            if rng.random() < 0.6:
                # make M itself 13-smooth-ish / just above a smooth number
                sm = smooth_numbers([2, 3, 5, 7, 11, 13], M)
                M = rng.choice(sm[-40:]) + rng.choice([0, 0, 0, 1, 2, 5])
            if rng.random() < 0.15:
                a = rng.randrange(1, 11)
                M = rng.randrange(13 ** a, 14 * 13 ** (a - 1))
            Ms.append(max(M, 13))
        jobs = [(M, rng.randrange(10**9)) for M in Ms]
        n = 0; bad = 0; labs = {}; maxD = 0; small_viol = 0; with13 = 0
        with Pool(nproc) as pool:
            for res in pool.imap_unordered(job_lowdeg, jobs):
                for (M, lab, x, d, viol, nD, n13) in res:
                    n += 1; labs[lab] = labs.get(lab, 0) + 1; maxD = max(maxD, nD); with13 += (n13 > 0)
                    if d:
                        bad += 1
                        if len(viol[0]) <= 14:
                            small_viol += 1
                        if bad <= 10:
                            print("LOWDEG SET DEFICIENT", M, lab, x, d, "violator", viol, flush=True)
        print(f"mode=lowdeg seed={seed}: #M={len(Ms)} max M={max(Ms)} windows={n} {labs} max|D|={maxD} "
              f"windows with a multiple of 13 in D={with13} deficient={bad} (violators of size<=14: {small_viol}) time={time.time()-t0:.0f}s")
