"""Run a list of hill-climbing jobs (one per line: OBJ P L BUDGET_SECONDS) with 4 workers.
   python campaign_jobs.py JOBFILE SEED > LOG"""
import sys, time
from multiprocessing import Pool
import climb


def job(args):
    seed, obj, p, L, budget = args
    try:
        b, x, line = climb.run(seed, p, L, obj, 2, 10 ** 6, verbose=False, budget=budget)
        return (obj, p, L, b[0], line)
    except Exception as e:
        return (obj, p, L, -1, "ERROR %s %s %s %r" % (obj, p, L, e))


if __name__ == "__main__":
    lines = [l.split() for l in open(sys.argv[1]) if l.strip() and not l.startswith("#")]
    seed0 = int(sys.argv[2])
    jobs = [(seed0 + i, o, int(p), int(L), float(b)) for i, (o, p, L, b) in enumerate(lines)]
    t0 = time.time()
    res = {}
    with Pool(4) as pool:
        for obj, p, L, val, line in pool.imap_unordered(job, jobs):
            print(line, flush=True)
            res.setdefault(obj, []).append((val, p, L))
    print("\nSUMMARY %.0fs" % (time.time() - t0))
    for o in sorted(res):
        v = sorted(res[o], reverse=True)
        print("%-12s worst %.3f at %s; failures (L, p): %s" % (o, v[0][0], v[0][1:], sorted((L, p) for val, p, L in v if val > 1)))
