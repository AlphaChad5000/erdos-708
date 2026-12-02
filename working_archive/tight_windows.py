"""Matching searches on long windows built around the tight configurations of Section 7.5.

For every window (x, x+M] tested, K is the set of ALL k in [2, M] with at most 23 neighbours.
"No violator" means: there is no X with |N(X)| < |X| and |N(X)| <= 23.  It is decided exactly:
a vectorised greedy matching of K (referee6/vec.py); if greedy fails, a maximum matching of K
(referee6/r6lib.py); if K is not saturated, an exact search for a small violator.

Families (delta = the cofactor of the proof, N = number of multiples of delta in the window):
  F7   Step 6, r = 7 :  delta = 7u,  u 7-smooth,  N = 13, 13 delta <= M < 14 delta   (M >= 91)
  F11  Step 6, r = 11:  delta = 11u, u 11-smooth, N = 13, 13 delta <= M < 14 delta   (M >= 143)
  F4   Step 4, eps=10:  delta = 13D, D 11-smooth or 13, N = 13, 13 delta <= M < 14 delta (M >= 169)
  F4b  Step 4, r = 17, 19: delta = 17D or 19, r <= N <= 22
  F5   Step 5: delta in {2,3,4,6,8,9,12,...}, 17 <= N <= 22, 17 delta <= M < 23 delta

For the small scales the window position x runs over EVERY residue of a structural period P
(P fixes the position of the multiples of delta, of the secondary facets of the proof, and the
pattern of small primes in the block of cofactors), each residue with several "lifts" x + P*t
(t = 0 and random t), which randomises everything the period does not fix.  Larger scales are
sampled.  A window is counted as "tight" when it has the structure in which the proof has no slack:
  F7 : the 13 cofactors contain only 2 integers coprime to 30   (condition (dagger) can fail)
  F11: the 13 cofactors contain only 1 integer coprime to 210
  F4 : some 11-smooth d1 has exactly 11 multiples in the window, exactly one of them a multiple of delta
On a random subsample (of all windows, and separately of tight windows) two further things are done:
the author's independent matching code (violator_sample.deficiency) is run and compared, and the
exact minimum surplus  min |H| - #{k : N(k) subset H}  over unions H with |H| <= 23 is computed.

usage: python tight_windows.py FAMILY [nproc] [mode]      mode: full (default) | quick
"""
import os, sys, time
from math import gcd
from multiprocessing import Pool
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "referee6"))
sys.path.insert(0, HERE)
import vec, r6lib                 # noqa: E402
import adversarial as adv         # noqa: E402  (min_surplus)
import violator_sample as vs      # noqa: E402  (author's independent matching)

CAP = 23
CH = 1 << 15
SEED = 708
STATE_LIMIT = 20000


def lcm(*a):
    l = 1
    for v in a:
        l = l * v // gcd(l, v)
    return l


def smooth(n, pmax):
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        if p > pmax:
            break
        while n % p == 0:
            n //= p
    return n == 1


def coprime_table(Q, blk=13):
    return np.array([sum(1 for i in range(blk) if gcd(r + i, Q) == 1) for r in range(Q)], dtype=np.int64)


T30 = coprime_table(30)
T210 = coprime_table(210)


def cnt(xs, M, d):
    return (xs + M) // d - xs // d


def d1_list(M):
    return [d for d in range(M // 12 + 1, M // 11 + 1) if smooth(d, 11)]


def tight_mask(fam, M, delta, xs):
    j0 = xs // delta + 1
    if fam == "F7":
        return T30[j0 % 30] <= 2
    if fam == "F11":
        return T210[j0 % 210] <= 1
    if fam == "F4":
        m = np.zeros(len(xs), dtype=bool)
        for d1 in d1_list(M):
            m |= (cnt(xs, M, d1) == 11) & (cnt(xs, M, lcm(d1, delta)) == 1)
        return m
    return np.zeros(len(xs), dtype=bool)


def reservoir(resv, xs, rng, nsub):
    if len(xs) == 0 or nsub == 0:
        return resv
    keys = rng.random(len(xs))
    k0, x0 = resv
    keys = np.concatenate([k0, keys])
    xs = np.concatenate([x0, xs])
    if len(keys) > nsub:
        sel = np.argpartition(keys, nsub)[:nsub]
        keys, xs = keys[sel], xs[sel]
    return keys, xs


def exact_extras(M, x, out, kind):
    nb = r6lib.neighbourhoods(M, x, CAP)
    match, owner = r6lib.max_matching(nb)
    bad, cands = vs.deficiency(M, x, CAP)
    out["xc"] += 1
    if cands != len(nb) or bad != len(nb) - len(match):
        out["xc_bad"].append((M, x, cands, len(nb), bad, len(nb) - len(match)))
    if nb:
        s, complete = adv.min_surplus(nb, CAP, STATE_LIMIT)
        if not complete:
            out["inc"] += 1
        key = "%s:%d" % (kind, s)
        out["sur"][key] = out["sur"].get(key, 0) + 1
        if s < 0:
            out["viol"].append((M, x, "surplus<0"))


def work(job):
    fam, M, delta, P, R, nsample, Nlo, Nhi, nsub = job
    vec._SETUP.clear()                                   # the divisor tables take about M^3/64 bytes per M: keep one
    CH = max(2048, min(1 << 15, 150000 // ((M + 63) // 64)))   # smaller batches for long windows (memory)
    rng = np.random.default_rng([SEED, M, delta, P % (1 << 31)])
    if nsample:
        nsample = max(2000, int(nsample * min(1.0, 500.0 / M)))      # fewer samples for long windows (cost grows with M)
        res = rng.integers(0, P, size=nsample, dtype=np.int64)
    else:
        res = np.arange(P, dtype=np.int64)
    c = cnt(res, M, delta)
    res = res[(c >= Nlo) & (c <= Nhi)]
    out = dict(fam=fam, n=0, tight=0, gfail=0, unsat=0, viol=[], kmax=0, sur={}, xc=0, xc_bad=[], inc=0)
    if len(res) == 0:
        return out
    tmax = max(2, (1 << 46) // P)
    empty = (np.zeros(0), np.zeros(0, dtype=np.int64))
    r_any, r_tight = empty, empty
    for lift in range(R):
        if lift == 0:
            xs = res
        else:
            xs = res + P * rng.integers(1, tmax, size=len(res), dtype=np.int64)
        for a in range(0, len(xs), CH):
            ch = xs[a:a + CH]
            idx, kmax = vec.screen(M, ch)
            out["n"] += len(ch)
            out["gfail"] += len(idx)
            out["kmax"] = max(out["kmax"], kmax)
            for j in idx:
                x = int(ch[j])
                nb = r6lib.neighbourhoods(M, x, CAP)
                match, owner = r6lib.max_matching(nb)
                if len(match) < len(nb):
                    out["unsat"] += 1
                    v = r6lib.small_violator(nb, CAP)
                    if v is not None:
                        out["viol"].append((M, x, v))
            tm = tight_mask(fam, M, delta, ch)
            out["tight"] += int(tm.sum())
            r_any = reservoir(r_any, ch, rng, nsub)
            r_tight = reservoir(r_tight, ch[tm], rng, nsub)
    for x in r_any[1]:
        exact_extras(M, int(x), out, "any")
    for x in r_tight[1]:
        exact_extras(M, int(x), out, "tight")
    return out


def spread(lo, hi, n):
    """about n integers spread over [lo, hi), always including both ends."""
    if hi - lo <= n:
        return list(range(lo, hi))
    return sorted(set(int(v) for v in np.linspace(lo, hi - 1, n)))


def jobs_for(fam, quick):
    J = []
    NS = 20000 if quick else 150000
    if fam == "F7":
        full, samp, R = ([1], [7], 2) if quick else ([1, 2, 3, 4, 5, 6], [7, 8, 9, 10, 12, 14, 15, 16, 18, 20], 6)
        for u in full:
            d = 7 * u
            for M in range(13 * d, 14 * d):
                J.append((fam, M, d, 30030 * u, R, 0, 13, 13, 8))
        for u in samp:
            d = 7 * u
            for M in spread(13 * d, 14 * d, 12):
                J.append((fam, M, d, 30030 * u, 2, NS, 13, 13, 8))
    elif fam == "F11":
        full, samp, R = ([1], [5], 2) if quick else ([1, 2, 3, 4], [5, 6, 7, 8, 9, 10, 11, 12], 6)
        for u in full:
            d = 11 * u
            for M in range(13 * d, 14 * d):
                J.append((fam, M, d, 30030 * u, R, 0, 13, 13, 8))
        for u in samp:
            d = 11 * u
            for M in spread(13 * d, 14 * d, 12):
                J.append((fam, M, d, 30030 * u, 2, NS, 13, 13, 8))
    elif fam == "F4":
        Ds = [1, 3] if quick else [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]
        for D in Ds:
            d = 13 * D
            d1s = sorted(set(d1 for M in range(13 * d, 14 * d) for d1 in d1_list(M)))
            P = lcm(2310 * d, *d1s)
            if P <= 1_000_000:
                R = 2 if quick else (8 if D == 1 else 3)
                for M in range(13 * d, 14 * d):
                    J.append((fam, M, d, P, R, 0, 13, 13, 8))
            else:
                for M in spread(13 * d, 14 * d, 12):
                    J.append((fam, M, d, P, 2, NS, 13, 13, 8))
    elif fam == "F4b":
        for r, d in ((17, 17), (17, 34), (19, 19)):
            for M in spread(r * d, 23 * d, 6 if quick else 40):
                J.append((fam, M, d, 30030 * d, 2, NS, r, 22, 4))
    elif fam == "F5":
        full, samp, R = ([2, 4], [16], 1) if quick else ([2, 3, 4, 6, 8, 9, 12], [16, 18, 24, 27, 32, 36, 48], 2)
        for d in full:
            for M in range(17 * d, 23 * d):
                J.append((fam, M, d, 33915 * d, R, 0, 17, 22, 4))
        for d in samp:
            for M in spread(17 * d, 23 * d, 16):
                J.append((fam, M, d, 33915 * d, 2, NS, 17, 22, 4))
    else:
        raise SystemExit("unknown family " + fam)
    J.sort(key=lambda j: -(j[1] * (j[5] if j[5] else j[3]) * j[4]))
    return J


def main():
    fam = sys.argv[1]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    quick = len(sys.argv) > 3 and sys.argv[3] == "quick"
    jobs = jobs_for(fam, quick)
    t0 = time.time()
    tot = dict(n=0, tight=0, gfail=0, unsat=0, viol=[], kmax=0, sur={}, xc=0, xc_bad=[], inc=0)
    Ms = [j[1] for j in jobs]
    with Pool(nproc) as pool:
        for o in pool.imap_unordered(work, jobs, chunksize=1):
            for key in ("n", "tight", "gfail", "unsat", "xc", "inc"):
                tot[key] += o[key]
            tot["kmax"] = max(tot["kmax"], o["kmax"])
            tot["viol"].extend(o["viol"])
            tot["xc_bad"].extend(o["xc_bad"])
            for k, v in o["sur"].items():
                tot["sur"][k] = tot["sur"].get(k, 0) + v
    print("family %s (%s): %d jobs, M from %d to %d, seed %d" % (fam, "quick" if quick else "full", len(jobs), min(Ms), max(Ms), SEED))
    print("  windows tested: %d   of which tight structure: %d" % (tot["n"], tot["tight"]))
    print("  greedy matching of K failed (decided exactly instead): %d ; K not fully matchable: %d ; max |K|: %d"
          % (tot["gfail"], tot["unsat"], tot["kmax"]))
    print("  VIOLATORS (|N(X)| < |X|, |N(X)| <= 23): %d" % len(tot["viol"]))
    for v in tot["viol"][:10]:
        print("     ", v)
    print("  subsample: %d windows re-done with the author's independent matching code; disagreements: %d"
          % (tot["xc"], len(tot["xc_bad"])))
    for v in tot["xc_bad"][:10]:
        print("     ", v)
    print("  exact minimum surplus on the subsample (kind:surplus -> windows); searches cut by the state limit: %d" % tot["inc"])
    for k in sorted(tot["sur"], key=lambda s: (s.split(":")[0], int(s.split(":")[1]))):
        print("     %-10s %d" % (k, tot["sur"][k]))
    print("  time %.0f s, %d processes" % (time.time() - t0, nproc))


if __name__ == "__main__":
    main()
