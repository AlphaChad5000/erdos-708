"""Exhaustive search for violators of Theorem S' : every window, M in a range.

usage: python exhaustive.py MLO MHI [NPROC] [MAXPERIOD]

For each M all residues x mod PERIOD(M) are covered up to the reflection
x -> -x-M-1 (which reverses the window and preserves the graph).
Primes are ignored on the left: a violator cannot contain a prime
(|N(prime)| = M >= |X|... see Step 0; independently: a prime has |N| = M and
a violator with |N(X)| <= 17 containing a prime needs M <= 17, and then
|X| <= M - 1 < M = |N(X)|).
"""
import sys, time
from multiprocessing import Pool
from fastwin import Fast

_cache = {}


def work(args):
    M, a, b, P = args
    F = _cache.get(M)
    if F is None:
        _cache.clear()
        F = Fast(M)
        _cache[M] = F
    bad = []
    chk = F.check
    for x in range(a, b):
        r = chk(x % P)
        if r:
            bad.append(r)
    return (b - a, bad)


def main():
    mlo = int(sys.argv[1]); mhi = int(sys.argv[2])
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 16
    maxper = int(sys.argv[4]) if len(sys.argv) > 4 else 30_000_000
    tot = 0
    with Pool(nproc) as pool:
        for M in range(mlo, mhi + 1):
            t0 = time.time()
            F = Fast(M)
            P = F.period
            if P > maxper:
                print(f"M={M} period={P} SKIPPED (too large)", flush=True)
                continue
            c = (-M - 1) // 2
            lo, hi = c, c + P // 2 + 2          # covers Z/P up to reflection
            if hi - lo >= P:
                lo, hi = 0, P
            step = max(1000, min(200000, (hi - lo) // (nproc * 4) + 1))
            tasks = [(M, a, min(a + step, hi), P) for a in range(lo, hi, step)]
            n = 0; bad = []
            for cnt, b in pool.imap_unordered(work, tasks):
                n += cnt; bad.extend(b)
            tot += n
            print(f"M={M} ncand_types={len(F.K)} period={P} windows_tested={n} "
                  f"non_matchable={len(bad)} time={time.time()-t0:.0f}s", flush=True)
            for r in bad[:20]:
                print("   ", r, flush=True)
    print("TOTAL windows tested:", tot, flush=True)


if __name__ == "__main__":
    main()
