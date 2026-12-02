# Referee test of Lemma Sm on large / adversarial windows.
#  (1) own implementation of the recursive construction of the proof (reflib.construct)
#  (2) real maximum matching (Hopcroft-Karp) on the TRUE graph, X = all smooth numbers <= M
# usage: python smooth_big.py <primes: 11 or 13> <seed> <mode> [nproc]
import sys, random, time
from math import gcd
from multiprocessing import Pool
from reflib import *

def min_runs(Q, r):
    """start residues a (0<=a<Q) minimising #coprime to Q in a..a+r-1"""
    cop = [1 if gcd(a, Q) == 1 else 0 for a in range(Q)]
    best = None
    arg = []
    for a in range(Q):
        c = sum(cop[(a + j) % Q] for j in range(r))
        if best is None or c < best:
            best, arg = c, [a]
        elif c == best:
            arg.append(a)
    return best, arg

def windows_for(M, primes, sm, rng, nrand=3, ncent=6, ncof=10):
    """list of (label, x)"""
    out = [("zero", 0)]
    for _ in range(nrand):
        out.append(("random", rng.randrange(0, 10**15)))
    # centred windows
    for _ in range(ncent):
        N = 1
        for p in primes:
            e = 0
            while p ** (e + 1) <= M:
                e += 1
            mode = rng.choice(["full", "full", "plus", "drop"])
            if mode == "plus":
                e += rng.randrange(0, 4)
            elif mode == "drop":
                e = rng.randrange(0, e + 1)
            N *= p ** e
        j = rng.choice([1, M, M // 2, rng.randrange(1, M + 1), rng.randrange(1, M + 1)])
        u = rng.choice([1, 1, rng.randrange(1, 10**6)])
        while N * u - j < 0:
            u += 1
        out.append(("centred", N * u - j))
    # cofactor-adversarial windows: W/c is a run of r cofactors with the fewest coprime to Q
    Qs = [2, 6, 30, 210, 2310, 30030]
    for _ in range(ncof):
        Q = rng.choice(Qs[:len(primes)])
        cands = [c for c in sm if 2 <= M // c <= 60]
        if not cands:
            break
        c = rng.choice(cands)
        r = M // c
        s = M - r * c
        _, arg = min_runs(Q, r)
        a = rng.choice(arg)
        u = rng.choice([0, 0, 1, rng.randrange(0, 10**6)])
        j0 = a + Q * u
        if j0 < 1:
            j0 += Q
        t = rng.choice([s, c - 1, rng.randrange(s, c)])
        x = c * j0 - t - 1
        assert x >= 0
        # exactly r multiples of c, cofactors j0..j0+r-1
        first = ((x + c) // c) * c
        assert first == c * j0 and (x + M) // c - (x) // c == r
        out.append((f"cofactor(Q={Q},c={c},r={r})", x))
    # cofactor-adversarial with r+1 multiples starting on a minimal run for r+1
    for _ in range(ncof // 2):
        Q = rng.choice(Qs[:len(primes)])
        cands = [c for c in sm if 2 <= M // c <= 60 and M % c != 0]
        if not cands:
            break
        c = rng.choice(cands)
        r = M // c
        s = M - r * c
        _, arg = min_runs(Q, r + 1)
        a = rng.choice(arg)
        j0 = a + Q * rng.choice([0, 1, rng.randrange(0, 10**6)])
        if j0 < 1:
            j0 += Q
        t = rng.randrange(0, s)
        x = c * j0 - t - 1
        out.append((f"cofactor+1(Q={Q},c={c},r={r})", x))
    return out

def job(args):
    primes, M, seed, do_match = args
    rng = random.Random(seed)
    sm = smooth_numbers(primes, M)
    res = []
    for label, x in windows_for(M, primes, sm, rng):
        # (1) construction of the proof on X = all smooth <= M and on a random subset
        cons = "ok"
        try:
            check_construction(primes, sm, x, M)
            sub = [k for k in sm if rng.random() < 0.5]
            if sub:
                # window only needs length max(sub)
                L = max(sub)
                check_construction(primes, sub, x, L)
        except ConstructionFailure as e:
            cons = "FAIL " + repr(e.args)[:200]
        # (2) real matching on the true graph
        d, viol = (None, None)
        if do_match:
            d, viol = match_set(sm, x, M)
        res.append((M, label, x, len(sm), cons, d, viol))
    return res

if __name__ == "__main__":
    pmax = int(sys.argv[1])
    seed = int(sys.argv[2])
    mode = sys.argv[3]
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    primes = [p for p in (2, 3, 5, 7, 11, 13, 17, 19) if p <= pmax]
    rng = random.Random(seed)
    if mode == "small":      # every M (smooth or not) in a range
        Ms = list(range(12, 1201))
        do_match = True
    elif mode == "mid":      # all smooth M up to 2e4 plus neighbours
        sm = smooth_numbers(primes, 20000)
        Ms = sorted(set([m for m in sm if m >= 1200] + [m + 1 for m in sm if m >= 1200][::7]
                        + [m - 1 for m in sm if m >= 1200][::7]))
        do_match = True
    elif mode == "big":      # smooth M up to 1e5 (sample) + random M
        sm = smooth_numbers(primes, 100000)
        big = [m for m in sm if m >= 20000]
        Ms = sorted(set(rng.sample(big, min(len(big), 120)) + [100000, 99999, 2**16, 3**10, 5**7, 7**5, 11**4, 2**16 * 1 + 1]
                        + [rng.randrange(20000, 100001) for _ in range(20)]))
        do_match = True
    elif mode == "huge":     # construction only, M up to 3e6; matching not run
        sm = smooth_numbers(primes, 3_000_000)
        big = [m for m in sm if m >= 100000]
        Ms = sorted(set(rng.sample(big, 150) + [rng.randrange(10**5, 3 * 10**6) for _ in range(50)]))
        do_match = False
    elif mode == "huge_match":  # a few real matchings at M ~ 1e6
        sm = smooth_numbers(primes, 1_000_000)
        big = [m for m in sm if m >= 300000]
        Ms = sorted(set(rng.sample(big, 12) + [10**6]))
        do_match = True
    t0 = time.time()
    jobs = [(primes, M, rng.randrange(10**9), do_match) for M in Ms]
    nwin = 0; ncons_fail = 0; nmatch_fail = 0; nmatch = 0
    labels = {}
    with Pool(nproc) as pool:
        for res in pool.imap_unordered(job, jobs, chunksize=1):
            for (M, label, x, nX, cons, d, viol) in res:
                nwin += 1
                lab = label.split("(")[0]
                labels[lab] = labels.get(lab, 0) + 1
                if cons != "ok":
                    ncons_fail += 1
                    if ncons_fail <= 15:
                        print("CONSTRUCTION FAIL", M, label, x, cons, flush=True)
                if d is not None:
                    nmatch += 1
                    if d != 0:
                        nmatch_fail += 1
                        if nmatch_fail <= 15:
                            print("MATCHING DEFICIENT", M, label, x, "def", d, "violator", viol[0][:40], "N", viol[1][:40], flush=True)
    print(f"primes<={pmax} mode={mode} seed={seed}: #M={len(Ms)} (max {max(Ms)}) windows={nwin} {labels} "
          f"construction failures={ncons_fail} (each window: full set + random subset) "
          f"true-graph matchings run={nmatch} deficient={nmatch_fail} time={time.time()-t0:.0f}s")
