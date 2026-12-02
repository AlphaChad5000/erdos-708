"""Every rule at every window position (modulo the capped period prod r^{a_r},
a_r = floor(log_r(L/p))), for all L in [LMIN, LMAX] and primes 5 <= p <= L/2.
Each failure is compared with the exact optimum (max flow).  4 workers.

  python exh.py LMIN LMAX [rules]
"""
import sys, time, random
from multiprocessing import Pool
import gm


def work(args):
    L, p, rules = args
    inst = gm.Inst(p, L)
    rng = random.Random(L * 1000 + p)
    fails = {r: 0 for r in rules}
    first = {r: None for r in rules}
    worst = {r: 0.0 for r in rules}
    mfbad = 0
    n = 0
    for x in range(inst.period):
        w = inst.window(x)
        n += 1
        anyf = False
        for r in rules:
            g = gm.greedy(w, r, rng=rng)
            if g["unserved"]:
                anyf = True
                fails[r] += 1
                if first[r] is None:
                    first[r] = (L, p, x, g["first_fail"])
        if anyf and gm.maxflow(w) != gm.total_demand(inst):
            mfbad += 1
    return L, p, n, fails, first, mfbad


if __name__ == "__main__":
    LMIN, LMAX = int(sys.argv[1]), int(sys.argv[2])
    rules = sys.argv[3].split(",") if len(sys.argv) > 3 else [r for r in gm.RULES if r not in ("pressure", "advpress", "extarget")]
    jobs = []
    for L in range(LMIN, LMAX + 1):
        for p in gm.primes_upto(L // 2):
            if p >= 5:
                jobs.append((L, p, rules))
    t0 = time.time()
    tot = 0
    F = {r: 0 for r in rules}
    FIRST = {r: None for r in rules}
    MF = 0
    with Pool(4) as pool:
        for L, p, n, fails, first, mfbad in pool.imap_unordered(work, jobs, chunksize=4):
            tot += n
            MF += mfbad
            for r in rules:
                F[r] += fails[r]
                if first[r] is not None and (FIRST[r] is None or first[r] < FIRST[r]):
                    FIRST[r] = first[r]
    print("every window position, %d <= L <= %d, 5 <= p <= L/2: %d windows, %.0fs" % (LMIN, LMAX, tot, time.time() - t0))
    for r in rules:
        print("  %-9s failures %d  first %s" % (r, F[r], FIRST[r]))
    print("  windows where (M) itself failed:", MF)
