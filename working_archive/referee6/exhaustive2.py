# Referee 6: exhaustive search for larger M using the effective period:
#   a number k can belong to a violator with |N(X)| <= 23 only if |N(k)| <= 23 for the window at hand;
#   k is discarded for a given M when |N(k)| > 23 for EVERY window position (decided by enumerating x modulo
#   lcm(facets of k)).  The graph on the remaining k depends on x only modulo P = lcm of their facets.
# usage: python exhaustive2.py M1 M2 ... [--nproc n] [--maxperiod p]
import sys, time
import numpy as np
from multiprocessing import Pool
import vec, eff_period

TASK = 1 << 20
SUB = 1 << 15

def work(args):
    M, a, b = args
    n = f = 0
    viol = []
    kmax = 0
    for s in range(a, b, SUB):
        xs = np.arange(s, min(s + SUB, b), dtype=np.int64)
        n1, f1, v1, k1 = vec.check_many(M, xs)
        n += n1; f += f1; viol.extend(v1); kmax = max(kmax, k1)
    return n, f, viol, kmax

def main():
    args = sys.argv[1:]
    nproc = 20
    maxperiod = 10 ** 9
    Ms = []
    i = 0
    while i < len(args):
        if args[i] == "--nproc":
            nproc = int(args[i + 1]); i += 2
        elif args[i] == "--maxperiod":
            maxperiod = int(float(args[i + 1])); i += 2
        else:
            Ms.append(int(args[i])); i += 1
    t00 = time.time()
    with Pool(nproc) as pool:
        for M in Ms:
            t0 = time.time()
            sv = eff_period.survivors(M)
            P = 1
            for k, fac in sv:
                for d in fac:
                    P = eff_period.lcm(P, d)
            if P > maxperiod:
                print("M=%d effective period %d exceeds limit, skipped" % (M, P), flush=True)
                continue
            tasks = [(M, a, min(a + TASK, P)) for a in range(0, P, TASK)]
            n = f = 0
            viol = []
            kmax = 0
            for (n1, f1, v1, k1) in pool.imap_unordered(work, tasks, chunksize=1):
                n += n1; f += f1; viol.extend(v1); kmax = max(kmax, k1)
            print("M=%d survivors=%d effective period=%d windows=%d greedy-fail(exact recheck)=%d max|K|=%d VIOLATORS=%d %.1fs"
                  % (M, len(sv), P, n, f, kmax, len(viol), time.time() - t0), flush=True)
            for v in viol[:5]:
                print("   VIOLATOR", v, flush=True)
    print("total time %.1f" % (time.time() - t00))

if __name__ == "__main__":
    main()
