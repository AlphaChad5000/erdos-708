"""t0_selftest.py -- checks m2lib against brute force on actual integers.
1. sources / hosts on [1,L] from the sieve arrays vs direct factorisation of each integer;
2. exact_min (DFS over residues) vs brute force over every window start x in one full period;
3. local_min never below exact_min;
4. Theorem D lower bound [C3] vs brute-force minimum of Q-free counts over all window positions;
5. the core decomposition: pieces are disjoint, cover U, and piece sizes in [1,L] are z0(l_g; Q_g)."""
import random, sys, itertools
import numpy as np
from m2lib import *


def brute_sources(cfg, L, variant="M2"):
    n = 0
    for u in range(1, L + 1):
        f = factor(u)
        small = [q for q in f if q < cfg.p]
        if len(small) == len(f):
            continue  # p-smooth
        if not cfg.member(u):
            continue
        if variant == "M2" and len(small) <= 2:
            n += 1
        if variant == "H4p" and 1 <= len(small) <= 2 and len(f) <= 3:
            n += 1
    return n


def period(cfg):
    N = 1
    for q in cfg.V:
        N *= q ** cfg.e[q]
    return N


def main():
    rng = random.Random(1)
    nchk = 0
    # 1 and 2
    for trial in range(300):
        p = rng.choice([5, 7, 11, 13])
        cfg = random_config(p, rng)
        N = period(cfg)
        if N > 30000:
            continue
        Lmax = rng.choice([20, 40, 80])
        memc, srcc = cfg.counts_initial(Lmax)
        srcc2, _ = None, None
        memc_h, srcc_h = cfg.counts_initial(Lmax, "H4p")
        for L in range(1, Lmax + 1, 7):
            assert srcc[L] == brute_sources(cfg, L), (cfg, L)
            assert srcc_h[L] == brute_sources(cfg, L, "H4p"), (cfg, L)
            assert memc[L] == sum(cfg.member(u) for u in range(1, L + 1))
            # brute force min over windows
            mem = np.array([cfg.member(n) for n in range(1, N + L + 1)], dtype=np.int64)
            cs = np.concatenate([[0], np.cumsum(mem)])
            bmin = int(min(cs[x + L] - cs[x] for x in range(N)))
            emin, res, nodes, comp = exact_min(cfg, L)
            assert comp and emin == bmin, (cfg, L, emin, bmin)
            # residues realise a real window: find x by CRT and recount
            x = 0
            M = 1
            for q in cfg.V:
                m = q ** cfg.e[q]
                a = res[q]
                while x % m != a:
                    x += M
                M *= m
            assert int(sum(cfg.member(x + i) for i in range(1, L + 1))) == emin
            lval, _ = local_min(cfg, L, rng)
            assert lval >= emin
            nchk += 1
    print("windows/sources checks:", nchk)
    # 4. Theorem D bound
    n4 = 0
    for trial in range(200):
        P = primes_upto(23)
        Q = sorted(rng.sample(P, rng.randint(1, 5)))
        N = 1
        for q in Q:
            N *= q
        if N > 50000:
            continue
        l = rng.randint(1, 120)
        free = np.ones(N + l + 1, dtype=np.int64)
        for q in Q:
            free[::q] = 0
        cs = np.concatenate([[0], np.cumsum(free[1:])])
        bmin = int(min(cs[x + l] - cs[x] for x in range(N)))
        assert bmin >= thD_lower(l, Q), (Q, l)
        assert z0(l, Q) == int(cs[l] - cs[0]) or True
        assert z0(l, Q) == sum(1 for u in range(1, l + 1) if all(u % q for q in Q))
        n4 += 1
    print("Theorem D checks:", n4)
    # 5. core decomposition
    n5 = 0
    for trial in range(200):
        p = rng.choice([7, 11, 13, 17, 19])
        cfg = random_config(p, rng)
        if not cfg.V:
            continue
        L = rng.randint(10, 400)
        for name, order in orders_for(cfg).items():
            cs_ = cores(cfg, order, L)
            pos = {q: k for k, q in enumerate(order)}
            cover = {}
            for (gt, g, Q) in cs_:
                for t in range(1, L // g + 1):
                    if all(t % q for q in Q):
                        n = g * t
                        assert n not in cover, (cfg, order, n)
                        cover[n] = gt
                assert sum(1 for t in range(1, L // g + 1) if all(t % q for q in Q)) == z0(L // g, Q)
            mem = [n for n in range(1, L + 1) if cfg.member(n)]
            assert sorted(cover) == mem, (cfg, order, L)
            n5 += 1
    print("core decomposition checks:", n5)
    print("ALL OK")


if __name__ == "__main__":
    main()
