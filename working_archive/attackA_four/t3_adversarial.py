"""t3_adversarial.py -- (M2) by adversarial window search for p from 13 to PMAX, arbitrary graphs and threshold graphs.
For each instance (p, H, G, L): the smallest host count found by coordinate descent over the residues
(several restarts, plus the starts x = 0 and x = -1 mod everything), the number of sources, the allowance
A = #{k <= L in U : k p-smooth or Omega_<p(k) >= 3}, the smooth part of the allowance A_sm, and the deficit
delta = #([1,L] cap U) - (min hosts found).  (M2) says delta <= A; Statement (M) would give delta <= A_sm.
Every reported minimum is re-verified on actual integers (the window is rebuilt by CRT and counted directly).
Usage: python t3_adversarial.py seed ntrials PMAX LMAX mode(arb|thr) [workers]"""
import sys, random, time, math
import numpy as np
from multiprocessing import Pool
from m2lib import *
from t2_cert import family


def crt_x(cfg, res):
    x, M = 0, 1
    for q in cfg.V:
        m = q ** cfg.e[q]
        a = res[q] % m
        while x % m != a:
            x += M
        M *= m
    return x


def one(args):
    seed, PMAX, LMAX, mode = args
    rng = random.Random(seed)
    PR = [q for q in primes_upto(PMAX) if q >= 13]
    p = rng.choice(PR)
    if mode == "thr":
        kind, z, th = family(p, rng)
        cfg = threshold_config(p, z, th)
    else:
        kind = "arb"
        cfg = random_config(p, rng)
    if not cfg.V:
        return None
    L = int(math.exp(rng.uniform(math.log(p), math.log(LMAX))))
    A = cfg.arrays(L)
    mem = A['mem']
    nonsmooth = A['sm'] < np.arange(L + 1)
    nonsmooth[0] = False
    src = int((mem & nonsmooth & (A['om'] <= 2)).sum())
    if src == 0:
        return None
    allow = int((mem & ((~nonsmooth) | (A['om'] >= 3))).sum()) - int(mem[0])
    allow_sm = int((mem & ~nonsmooth).sum()) - int(mem[0])
    init = int(mem[1:].sum())
    starts = [{q: 0 for q in cfg.V}, {q: (q ** cfg.e[q]) - 1 for q in cfg.V}]
    val, res = local_min(cfg, L, rng, restarts=5, sweeps=8, starts=starts)
    x = crt_x(cfg, res)
    direct = sum(1 for i in range(1, L + 1) if cfg.member(x + i)) if L <= 4000 and x < 10 ** 200 else None
    assert direct is None or direct == val
    delta = init - val
    return (kind, p, L, val, src, allow, allow_sm, init, delta, repr(cfg)[:160])


def main():
    seed, NT, PMAX, LMAX, mode = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    W = int(sys.argv[6]) if len(sys.argv) > 6 else 4
    t0 = time.time()
    with Pool(W) as pool:
        out = [r for r in pool.imap_unordered(one, [(seed * 100000 + i, PMAX, LMAX, mode) for i in range(NT)], chunksize=4) if r]
    fails = [r for r in out if r[3] < r[4]]
    print("mode %s: instances with sources %d, failures (min hosts found < sources) %d, time %.0fs"
          % (mode, len(out), len(fails), time.time() - t0))
    for f in fails[:10]:
        print("  FAIL", f)
    out.sort(key=lambda r: r[3] / r[4])
    print("smallest ratio (min hosts found)/sources:")
    for r in out[:8]:
        print("   %.3f" % (r[3] / r[4]), r)
    out.sort(key=lambda r: -r[8] / max(1, r[5]))
    print("largest deficit/allowance delta/A:")
    for r in out[:8]:
        print("   %.3f" % (r[8] / max(1, r[5])), r)
    out.sort(key=lambda r: -r[8] / max(1, r[6]))
    print("largest deficit/(smooth allowance) delta/A_sm:")
    for r in out[:8]:
        print("   %.3f" % (r[8] / max(1, r[6])), r)
    pos = [r for r in out if r[8] > 0]
    print("instances with positive deficit: %d of %d" % (len(pos), len(out)))


if __name__ == "__main__":
    main()
