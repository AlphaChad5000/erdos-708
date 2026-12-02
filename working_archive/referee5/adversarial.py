"""Random and adversarial windows, M in [MLO, MHI].

usage: python adversarial.py MLO MHI [NPROC] [NRANDOM] [SEED]

Families of windows I = {x+1..x+M} per M:
 R  : x uniform in [0, 10^18)
 H  : a highly divisible integer h = Hbase * r placed at every position
      j0 in {-2..M+1} of the window (inside, at the ends, just outside).
      Hbase runs over lcm(1..floor(M/2)), lcm of the 13-smooth numbers
      <= M, 2310, 30030, 510510, 2^7 3^4 5^3 7^2 11 13, 12252240.
 D  : for every integer delta with 13 delta <= M < 18 delta, windows whose
      first multiple of delta is t0*delta, for all delta admissible x, with
      the 13 cofactors t0..t0+12 centred on a multiple of 30 / 210 / 2310 /
      30030 (t0 = c*j - 6), or t0 = 114 mod 2310 (13 consecutive cofactors
      none coprime to 2310), or t0 small.
A window is clean iff the set of ALL composite k <= M with |N(k)| <= 17 is
matchable into I (see fastwin.py); clean => no violator of size <= 18.
"""
import sys, time, random
from multiprocessing import Pool
from fastwin import Fast
from r5lib import lcm, prime_factors


def lcm_range(n):
    L = 1
    for i in range(2, n + 1):
        L = lcm(L, i)
    return L


def lcm_smooth(M, B=13):
    L = 1
    for k in range(2, M + 1):
        if prime_factors(k)[-1] <= B:
            L = lcm(L, k)
    return L


def t0_list(rnd):
    out = set([1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14])
    for j in list(range(1, 16)) + [21, 22, 26, 33, 35, 39, 49, 55, 65, 77, 91, 143, 1001]:
        out.add(30 * j - 6)
    for j in list(range(1, 14)) + [22, 26, 121, 143, 169]:
        out.add(210 * j - 6)
    for j in list(range(1, 8)) + [13, 26, 169]:
        out.add(2310 * j - 6)
    for j in (1, 2, 3, 13):
        out.add(30030 * j - 6)
    for j in list(range(0, 14)) + [26, 169]:
        out.add(114 + 2310 * j)
    # mirror image of the 114..126 block
    for j in range(1, 4):
        out.add(2310 * j - 126)
    for _ in range(6):
        out.add(rnd.randrange(1, 10 ** 9))
    return sorted(out)


def work(args):
    M, nrand, seed = args
    rnd = random.Random(seed * 100003 + M)
    F = Fast(M)
    chk = F.check
    counts = {"R": 0, "H": 0, "D": 0}
    bad = []
    seen = set()

    def test(x, fam):
        if x < 0 or x in seen:
            return
        seen.add(x)
        counts[fam] += 1
        r = chk(x)
        if r:
            r["family"] = fam
            bad.append(r)

    # R
    for _ in range(nrand):
        test(rnd.randrange(10 ** 18), "R")
    # H
    bases = [lcm_range(M // 2), lcm_smooth(M), 2310, 30030, 510510,
             2 ** 7 * 3 ** 4 * 5 ** 3 * 7 ** 2 * 11 * 13, 12252240]
    for Hb in bases:
        for r in (1, 2, 3, 5, 13, rnd.randrange(1, 10 ** 6)):
            h = Hb * r
            for j0 in range(-2, M + 2):
                test(h - 1 - j0, "H")
    # D
    t0s = t0_list(rnd)
    for delta in range(M // 18 + 1, M // 13 + 1):
        if not (13 * delta <= M < 18 * delta):
            continue
        for t0 in t0s:
            for x in range((t0 - 1) * delta, t0 * delta):
                test(x, "D")
    return M, counts, bad, len(F.K)


def main():
    mlo = int(sys.argv[1]); mhi = int(sys.argv[2])
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 16
    nrand = int(sys.argv[4]) if len(sys.argv) > 4 else 3000
    t0 = time.time()
    tot = {"R": 0, "H": 0, "D": 0}
    nbad = 0
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 20261110
    tasks = [(M, nrand, seed) for M in range(mhi, mlo - 1, -1)]
    with Pool(nproc) as pool:
        for M, counts, bad, nk in pool.imap_unordered(work, tasks, chunksize=1):
            for f in tot:
                tot[f] += counts[f]
            nbad += len(bad)
            print(f"M={M} cand_types={nk} R={counts['R']} H={counts['H']} D={counts['D']} "
                  f"non_matchable={len(bad)}", flush=True)
            for r in bad[:10]:
                print("   ", r, flush=True)
    print("TOTAL", tot, "sum", sum(tot.values()), "non_matchable", nbad,
          "time %.0fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
