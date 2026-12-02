"""Targeted windows: the cofactor patterns where Case B (ii)/(iii) of the draft is tightest.

(iii) delta = 2^a, v = delta/2.  The multiples of v in I are v*{m0..m0+L-1}.
      H must contain all v*m with 2|m or 3|m or 5|m.  Take every residue of
      m0 mod 30 and every L in {26,27,28,...} for which that count is <= 19
      (the minimum is 18), i.e. the windows where a violator is 'almost'
      possible, and then run over many lifts m0 + 30 j and all compatible x, M.
(ii)  delta = 3u.  Same with multiples of 3, 7, 11, 13 of u, residues of
      m0 mod 3003, count = 18 (the minimum).
(i)   delta = 5v: multiples of 5, 7 (and 13) of v, residues mod 455, count
      equal to the minimum for that run length.

Every window is tested exactly as in fastwin.py (all composite k <= M with
|N(k)| <= 17 must be matchable).

usage: python tight.py [NPROC] [MMAX]
"""
import sys, time, random
from multiprocessing import Pool
from fastwin import Fast


def tight_residues(mods, P, L, thresh):
    """residues r mod P such that #{m in [r, r+L): some mod | m} <= thresh"""
    ind = [1 if any(n % m == 0 for m in mods) else 0 for n in range(P + L)]
    out = []
    s = sum(ind[:L])
    for r in range(P):
        if s <= thresh:
            out.append(r)
        s += ind[r + L] - ind[r]
    return out


def lifts(P, rnd, n):
    js = set(range(0, n))
    for mult in (7, 11, 13, 49, 77, 91, 121, 143, 169, 1001):
        for t in range(1, 6):
            js.add(mult * t)
    for _ in range(n // 4):
        js.add(rnd.randrange(10 ** 9))
    return sorted(js)


def work(args):
    case, base, M, nl = args            # base = v or u ; window length M
    rnd = random.Random(len(case) * 1000003 + base * 10007 + M)
    if case == "iii":
        mods, P, slack = [2, 3, 5], 30, 19
    elif case == "ii":
        mods, P, slack = [3, 7, 11, 13], 3003, 18
    else:
        mods, P, slack = [5, 7, 13], 455, None
    F = Fast(M)
    n = 0
    bad = []
    seen = set()
    for L in (M // base, M // base + 1):
        if slack is None:
            mn = min(sum(1 for m in range(r, r + L) if any(m % q == 0 for q in mods)) for r in range(P))
            res = tight_residues(mods, P, L, mn)
        else:
            res = tight_residues(mods, P, L, slack)
        for r in res:
            for j in lifts(P, rnd, nl):
                m0 = r + P * j
                if m0 < 1:
                    continue
                # multiples of base in (x, x+M] are exactly base*{m0..m0+L-1}
                for x in range((m0 - 1) * base, m0 * base):
                    if (x + M) // base - x // base != L:
                        continue
                    if x in seen:
                        continue
                    seen.add(x)
                    n += 1
                    rr = F.check(x)
                    if rr:
                        bad.append(rr)
    return case, base, M, n, bad


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    mmax = int(sys.argv[2]) if len(sys.argv) > 2 else 640
    tasks = []
    # (iii): delta = 2v, v = 2^(a-1)
    for a in range(1, 7):
        v = 2 ** (a - 1)
        delta = 2 * v
        for M in range(13 * delta, 18 * delta):
            if M <= mmax:
                tasks.append(("iii", v, M, 400))
    # (ii): delta = 3u
    for u in range(1, 17):
        delta = 3 * u
        for M in range(13 * delta, 18 * delta):
            if M <= mmax:
                tasks.append(("ii", u, M, 60))
    # (i): delta = 5v
    for v in range(1, 10):
        delta = 5 * v
        for M in range(13 * delta, 18 * delta):
            if M <= mmax:
                tasks.append(("i", v, M, 10))
    t0 = time.time()
    tot = {}
    nbad = 0
    with Pool(nproc) as pool:
        for case, base, M, n, bad in pool.imap_unordered(work, tasks, chunksize=1):
            tot[case] = tot.get(case, 0) + n
            nbad += len(bad)
            if bad:
                print("NON-MATCHABLE", case, base, M, bad[:5], flush=True)
    print("windows per case:", tot, "total", sum(tot.values()), "non_matchable", nbad,
          "tasks", len(tasks), "time %.0fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
