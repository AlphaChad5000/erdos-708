"""t1_exhaustive.py -- Statement (M2) for EVERY (H, G) with p in {5, 7, 11}, every window position, every L <= Lmax.
For each instance the host count is computed for every start x in one full period N = prod q^{e_q} (membership in U
is periodic with period N), from the membership array of the actual integers 1 .. N + Lmax.
Records: failures (hosts < sources), the smallest margin min_x hosts - sources, the smallest ratio, separately for
threshold instances (loop-inclusive neighbourhoods of the non-H primes form a chain) and for the others.
Usage: python t1_exhaustive.py p Lmax"""
import sys, time, itertools
import numpy as np
from m2lib import *


def is_threshold(cfg):
    rest = [r for r in cfg.P if r not in cfg.H]
    Ns = sorted([cfg.adj[r] for r in rest], key=len, reverse=True)
    for a, b in zip(Ns, Ns[1:]):
        if not b <= a:
            return False
    return True


def all_configs(p):
    P = primes_upto(p - 1)
    for k in range(len(P) + 1):
        for H in itertools.combinations(P, k):
            rest = [r for r in P if r not in H]
            pairs = [(a, b) for i, a in enumerate(rest) for b in rest[i:]]
            for mask in range(1 << len(pairs)):
                E = [pairs[j] for j in range(len(pairs)) if mask >> j & 1]
                yield Config(p, H, E)


def main():
    p = int(sys.argv[1])
    Lmax = int(sys.argv[2])
    t0 = time.time()
    stats = {True: dict(n=0, cases=0, fail=0, margin=None, ratio=None, dA=None),
             False: dict(n=0, cases=0, fail=0, margin=None, ratio=None, dA=None)}
    fails = []
    for cfg in all_configs(p):
        if not cfg.V:
            continue
        thr = is_threshold(cfg)
        N = 1
        for q in cfg.V:
            N *= q ** cfg.e[q]
        mem = cfg.window_vec(0, N + Lmax).astype(np.int64)
        cs = np.concatenate([[0], np.cumsum(mem)])
        _, srcc = cfg.counts_initial(Lmax)
        st = stats[thr]
        st['n'] += 1
        for L in range(1, Lmax + 1):
            s = int(srcc[L])
            if s == 0:
                continue
            mn = int((cs[L:L + N] - cs[0:N]).min())
            st['cases'] += 1
            m = mn - s
            r = mn / s
            if m < 0:
                st['fail'] += 1
                fails.append((cfg, L, mn, s))
            if st['margin'] is None or m < st['margin'][0]:
                st['margin'] = (m, L, mn, s, repr(cfg))
            if st['ratio'] is None or r < st['ratio'][0]:
                st['ratio'] = (r, L, mn, s, repr(cfg))
            init = int(cs[L])
            A = init - s                       # allowance: elements of U in [1,L] that are not sources
            dA = (init - mn) / A if A > 0 else 0.0
            if st['dA'] is None or dA > st['dA'][0]:
                st['dA'] = (dA, L, init - mn, A, repr(cfg))
    for thr in (True, False):
        st = stats[thr]
        print("p=%d Lmax=%d %s instances %d, (instance,L) cases with sources %d, failures %d"
              % (p, Lmax, "threshold" if thr else "non-threshold", st['n'], st['cases'], st['fail']))
        print("   smallest margin (hosts-sources, L, min hosts, sources, cfg):", st['margin'])
        print("   smallest ratio  (hosts/sources, L, min hosts, sources, cfg):", st['ratio'])
        print("   largest deficit/allowance (delta/A, L, delta, A, cfg):", st['dA'])
    for f in fails[:20]:
        print("FAIL", f)
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
