# Referee 6: large-scale random + adversarial window search using vec.py
# usage: python vec_search.py Mlo Mhi per_family seed [nproc] [Mstep]
# families for each M:
#   U  : uniform x in [0, 2^50)
#   Z  : every x in [0, 3M]
#   H  : x = L*t - s with L = lcm(1..m), 0 <= s <= M+1  (window touching a highly divisible number)
#   D  : delta-block windows: for delta with 13 <= M/delta < 24 the block of cofactors j0.. is placed
#        (a) at 114..126 mod 2310 (no cofactor coprime to 2310) and its mirror, with shifts,
#        (b) around multiples of 30, 210, 2310, 30030, (c) at random; all offsets inside a period of delta
#   T  : tight families: delta = 7u, 11u, 13u with exactly 13 multiples, cofactor blocks with the fewest
#        numbers coprime to 30 / 210 / 2310
import sys, time
from math import gcd
import numpy as np
from multiprocessing import Pool
import vec

def lcm_upto(n):
    l = 1
    for d in range(1, n + 1):
        l = l * d // gcd(l, d)
    return l

def gen(M, per, seed):
    rng = np.random.default_rng(seed * 100003 + M)
    out = {}
    out["U"] = rng.integers(0, 1 << 50, size=per, dtype=np.int64)
    out["Z"] = np.arange(0, 3 * M + 1, dtype=np.int64)
    Ls = [lcm_upto(m) for m in (8, 12, 16, 20, 24, 28)]
    parts = []
    for L in Ls:
        t = rng.integers(1, max(2, (1 << 55) // L), size=per // 12, dtype=np.int64)
        s = rng.integers(0, M + 2, size=per // 12, dtype=np.int64)
        parts.append(L * t - s)
    out["H"] = np.concatenate(parts)
    deltas = [d for d in range(2, M // 13 + 1) if 13 <= M // d < 24 or 13 <= -(-M // d) <= 24]
    parts = []
    if deltas:
        n_each = max(1, per // len(deltas))
        for delta in deltas:
            n1 = n_each // 3 + 1
            # (a)
            base = rng.choice(np.array([114, 2184]), size=n1)
            j0 = base + rng.integers(-12, 4, size=n1) + 2310 * rng.integers(0, 10 ** 6, size=n1)
            off = rng.integers(0, delta, size=n1)
            parts.append((j0 - 1) * delta + off)
            # (b)
            c = rng.choice(np.array([30, 210, 2310, 30030]), size=n1)
            j0 = c * rng.integers(1, 10 ** 6, size=n1) - rng.integers(0, 24, size=n1)
            off = rng.integers(0, delta, size=n1)
            parts.append((j0 - 1) * delta + off)
            # (c)
            j0 = rng.integers(1, 10 ** 9, size=n1)
            off = rng.integers(0, delta, size=n1)
            parts.append((j0 - 1) * delta + off)
        out["D"] = np.concatenate(parts).astype(np.int64)
    parts = []
    for r, blocks in ((13, [114, 2184]), (11, None), (7, None)):
        for u in range(1, M // (13 * r) + 1):
            delta = r * u
            if not (13 * delta <= M < 14 * delta):
                continue
            n1 = max(1, per // 6)
            if r == 13:
                j0 = rng.choice(np.array([114, 2184]), size=n1) + 2310 * rng.integers(0, 10 ** 6, size=n1)
            elif r == 11:
                j0 = 210 * rng.integers(1, 10 ** 6, size=n1) - 6 + rng.integers(-1, 2, size=n1)
            else:
                j0 = 30 * rng.integers(1, 10 ** 6, size=n1) - 6 + rng.integers(-1, 2, size=n1)
            # exactly 13 multiples with cofactors j0..j0+12: lo in ((j0-1)delta, j0 delta], hi=lo+M-1 in [(j0+12)delta,(j0+13)delta)
            lo_min = np.maximum((j0 - 1) * delta + 1, (j0 + 12) * delta - M + 1)
            lo_max = np.minimum(j0 * delta, (j0 + 13) * delta - M)
            ok = lo_min <= lo_max
            lo = lo_min + (rng.random(size=n1) * (lo_max - lo_min + 1)).astype(np.int64)
            lo = np.minimum(lo, lo_max)
            parts.append((lo - 1)[ok])
            parts.append((lo_min - 1)[ok][: n1 // 4])
            parts.append((lo_max - 1)[ok][: n1 // 4])
    if parts:
        out["T"] = np.concatenate(parts).astype(np.int64)
    for k in out:
        out[k] = out[k][out[k] >= 0]
    return out

def work(args):
    M, per, seed = args
    fam = gen(M, per, seed)
    res = {}
    for name, xs in fam.items():
        if len(xs) == 0:
            continue
        n = f = 0
        viol = []
        kmax = 0
        for a in range(0, len(xs), 1 << 15):
            n1, f1, v1, k1 = vec.check_many(M, xs[a:a + (1 << 15)])
            n += n1; f += f1; viol.extend(v1); kmax = max(kmax, k1)
        res[name] = (n, f, viol, kmax)
    return M, res

def main():
    Mlo, Mhi, per, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    nproc = int(sys.argv[5]) if len(sys.argv) > 5 else 18
    step = int(sys.argv[6]) if len(sys.argv) > 6 else 1
    t0 = time.time()
    tot = {}
    viols = []
    kmax = 0
    with Pool(nproc) as pool:
        for M, res in pool.imap_unordered(work, [(M, per, seed) for M in range(Mlo, Mhi + 1, step)], chunksize=1):
            for name, (n, f, v, k1) in res.items():
                t = tot.setdefault(name, [0, 0])
                t[0] += n; t[1] += f
                viols.extend(v)
                kmax = max(kmax, k1)
    print("M in [%d,%d] step %d, per-family %d, seed %d" % (Mlo, Mhi, step, per, seed))
    for name in sorted(tot):
        print("  family %s: windows=%d  greedy-fail -> exact recheck=%d" % (name, tot[name][0], tot[name][1]))
    print("  total windows=%d  max|K|=%d  VIOLATORS=%d" % (sum(t[0] for t in tot.values()), kmax, len(viols)))
    for v in viols[:10]:
        print("    ", v)
    print("time %.1f" % (time.time() - t0))

if __name__ == "__main__":
    main()
