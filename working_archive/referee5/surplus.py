"""Calibration: how close do windows come to a violator containing a multiple of 13?

For a window and a candidate k0 = 13*delta (|N(k0)| <= 17) define
    s(k0) = min over X with k0 in X, X subset of C(x), of |N(X)| - |X|.
Theorem S' (for |X| <= 18) says s >= 0 on such sets.  By the deficiency
version of Hall's theorem
    s(k0) = |N(k0)| - 1 - ( |C'| - nu(G') ),
G' = bipartite graph of C' = C(x) minus {k0} against I minus N(k0), nu = maximum matching.
Reports the histogram of min_k0 s(k0) over exhaustive (small M) and
structured windows.  s = 0 means a tight set (|N(X)| = |X|): the theorem
has no room to spare there.

usage: python surplus.py MLO MHI
"""
import sys, random
from collections import Counter
from fastwin import Fast
from r5lib import max_matching


def nu(masks):
    """maximum matching size: plain Kuhn (recursive), continues after failures."""
    owner = {}

    def aug(i, seen):
        m = masks[i]
        while m:
            b = m & -m
            m ^= b
            if seen[0] & b:
                continue
            seen[0] |= b
            if b not in owner or aug(owner[b], seen):
                owner[b] = i
                return True
        return False

    size = 0
    for i in range(len(masks)):
        if aug(i, [0]):
            size += 1
    return size


def min_surplus(F, x):
    ks, ms = F.cands(x)
    best = None
    arg = None
    for i, k0 in enumerate(ks):
        if k0 % 13:
            continue
        n0 = ms[i]
        rest = [m & ~n0 for j, m in enumerate(ms) if j != i]
        d = len(rest) - nu(rest)
        s = n0.bit_count() - 1 - d
        if best is None or s < best:
            best, arg = s, k0
    return best, arg


def main():
    mlo = int(sys.argv[1]); mhi = int(sys.argv[2])
    rnd = random.Random(99)
    for M in range(mlo, mhi + 1):
        F = Fast(M)
        hist = Counter()
        ex = {}
        xs = set()
        for delta in range(M // 18 + 1, M // 13 + 1):
            if not (13 * delta <= M < 18 * delta):
                continue
            for t0 in list(range(1, 40)) + [30 * j - 6 for j in range(2, 80)] + [114, 2424, 2310 - 126]:
                for x in range((t0 - 1) * delta, t0 * delta):
                    xs.add(x)
        for _ in range(3000):
            xs.add(rnd.randrange(10 ** 12))
        if F.period <= 800000:
            xs = set(range(F.period))
        for x in xs:
            s, k0 = min_surplus(F, x)
            if s is None:
                continue
            hist[s] += 1
            if s not in ex or x < ex[s][0]:
                ex[s] = (x, k0)
        if hist:
            lo = min(hist)
            print(f"M={M} windows={len(xs)} exhaustive={F.period <= 800000} "
                  f"min surplus={lo} at (x,k0)={ex[lo]}  hist={sorted(hist.items())[:4]}", flush=True)
        else:
            print(f"M={M} no window with a candidate multiple of 13", flush=True)


if __name__ == "__main__":
    main()
