"""Targeted search for a Hall violator of size <= 18 (Theorem S', n <= 18).

A violator X with |N(X)| = h < |X| <= 18 consists of composites with all prime factors <= 17
and with at most 17 neighbours.  For each sampled window we take ALL such composites and test
Hall's condition among them by maximum matching (stronger than needed: any size).

Windows are built to hit the configurations of the proof: a cofactor delta whose multiples in
the window number exactly N (13..17), with the block J of cofactors placed on chosen residues
(centred on a multiple of 30 or 210, the Jacobsthal block 114..126 mod 2310, or random).
"""
import sys, random, math, time
from multiprocessing import Pool

SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23]
CAP = 17


def factor17(n):
    out = []
    m = n
    for p in SMALL:
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p; e += 1
            out.append((p, e))
    return out if m == 1 else None


def deficiency(M, x, cap=None):
    cap = CAP if cap is None else cap
    I0 = x + 1
    adj = []
    for k in range(4, M + 1):
        f = factor17(k)
        if f is None or (len(f) == 1 and f[0][1] == 1):
            continue
        m = 0
        for p, e in f:
            d = k // p
            first = ((I0 + d - 1) // d) * d
            for b in range(first, x + M + 1, d):
                m |= 1 << (b - I0)
        if bin(m).count("1") <= cap:
            adj.append(m)
    owner = {}

    def tryk(j, seen):
        m = adj[j] & ~seen[0]
        while m:
            low = m & -m
            seen[0] |= low
            o = owner.get(low)
            if o is None or tryk(o, seen):
                owner[low] = j
                return True
            m = adj[j] & ~seen[0]
        return False

    bad = 0
    for j in range(len(adj)):
        if not tryk(j, [0]):
            bad += 1
    return bad, len(adj)


def make_window(rng):
    g = rng.choice([0, 0, 0, 1])
    delta = (2 ** rng.choice([0, 0, 1, 1, 2, 3, 4])) * (3 ** rng.choice([0, 0, 1, 2])) * \
            (5 ** rng.choice([0, 0, 0, 1])) * (13 ** g) * rng.choice([1, 1, 1, 7, 11])
    if delta == 1:
        delta = rng.choice([2, 3, 4, 6, 8, 9, 12])
    while delta > 60:
        delta //= rng.choice([2, 3])
    delta = max(delta, 2)
    N = rng.choice([13, 13, 13] + list(range(14, CAP + 1)))
    mode = rng.choice(["c30", "c210", "jac", "rand", "rand"])
    t = rng.randrange(1, 10 ** 6)
    if mode == "c30":
        j0 = 30 * t - 6
    elif mode == "c210":
        j0 = 210 * t - 6 + rng.randrange(-2, 3)
    elif mode == "jac":
        j0 = 2310 * t + rng.choice([114, 2184]) + rng.randrange(-1, 2)
    else:
        j0 = rng.randrange(1, 10 ** 7)
    # multiples of delta in the window are exactly delta*j0 .. delta*(j0+N-1)
    lo_first = delta * (j0 - 1) + 1          # x+1 >= this
    hi_first = delta * j0                    # x+1 <= this
    first = rng.randrange(lo_first, hi_first + 1)
    lo_last = delta * (j0 + N - 1)
    hi_last = delta * (j0 + N) - 1
    last = rng.randrange(lo_last, hi_last + 1)
    M = last - first + 1
    if M < 13 * delta:                        # need 13*delta <= M for k0 = 13*delta
        M = 13 * delta
        if first + M - 1 > hi_last:
            first = hi_last - M + 1
    return M, first - 1, delta, N, mode


def work(args):
    global CAP
    seed, CAP = args
    rng = random.Random(seed)
    res = []
    n = 0
    most = 0
    for _ in range(400):
        M, x, delta, N, mode = make_window(rng)
        if x < 0 or M > 1100:
            continue
        bad, cands = deficiency(M, x)
        n += 1
        most = max(most, cands)
        if bad:
            res.append((M, x, delta, N, mode, bad))
    return n, most, res


if __name__ == "__main__":
    W = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    cap = int(sys.argv[3]) if len(sys.argv) > 3 else 17
    t0 = time.time()
    with Pool(W) as pool:
        out = pool.map(work, [(sd, cap) for sd in range(5000, 5000 + jobs)])
    tot = sum(o[0] for o in out)
    most = max(o[1] for o in out)
    fails = [r for o in out for r in o[2]]
    print(f"windows tested: {tot}; cap {cap}: windows with a Hall violator among 23-smooth composites with at most cap neighbours: {len(fails)}; "
          f"most low-degree candidates in one window: {most}  ({time.time()-t0:.0f}s)")
    for r in fails[:10]:
        print("  FAIL", r)
