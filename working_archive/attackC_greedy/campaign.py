"""Campaign: hill-climb every rule on a grid of (p, L); 4 worker processes.

  python campaign.py TAG STARTS STEPS BUDGET_PER_JOB  [rules]  > campaignTAG.log
"""
import sys, time
from multiprocessing import Pool
import climb, gm

PS = [7, 11, 13, 17, 19, 23, 29, 31, 37, 41]
LS = [300, 1000, 3000, 10000]


def job(args):
    seed, p, L, rule, starts, steps, budget = args
    try:
        b, x, line = climb.run(seed, p, L, rule, starts, steps, verbose=False, budget=budget)
        return (rule, p, L, b[0], line)
    except Exception as e:
        return (rule, p, L, -1, "ERROR %s %s %s %r" % (rule, p, L, e))


if __name__ == "__main__":
    tag = sys.argv[1]
    starts, steps, budget = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    rules = sys.argv[5].split(",") if len(sys.argv) > 5 else gm.RULES
    jobs = []
    seed = 1000
    for L in LS:
        for p in PS:
            if 3 * p > L:
                continue
            for r in rules:
                seed += 1
                jobs.append((seed, p, L, r, starts, steps, budget))
    t0 = time.time()
    res = {}
    with Pool(4) as pool:
        for rule, p, L, val, line in pool.imap_unordered(job, jobs):
            print(line, flush=True)
            res.setdefault(rule, []).append((val, p, L))
    print("\nSUMMARY (worst ratio per rule; > 1 means the greedy failed)  %.0fs" % (time.time() - t0))
    for r in rules:
        v = sorted(res.get(r, []), reverse=True)
        fails = sorted([(L, p) for val, p, L in v if val > 1])
        print("%-9s worst %.3f at (p, L) = %s;  failures at (L, p): %s" % (r, v[0][0], v[0][1:], fails[:8]))
