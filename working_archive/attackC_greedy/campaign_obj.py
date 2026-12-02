"""Hill-climb one objective (rcb, crude, exc, or a rule name) on a list of (p, L);
4 worker processes.   python campaign_obj.py OBJ STARTS STEPS BUDGET "p:L,p:L,..." SEED"""
import sys, time
from multiprocessing import Pool
import climb


def job(args):
    seed, p, L, obj, starts, steps, budget = args
    try:
        b, x, line = climb.run(seed, p, L, obj, starts, steps, verbose=False, budget=budget)
        return (p, L, b[0], line)
    except Exception as e:
        return (p, L, -1, "ERROR %s %s %s %r" % (obj, p, L, e))


if __name__ == "__main__":
    obj = sys.argv[1]
    starts, steps, budget = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    pairs = [tuple(map(int, s.split(":"))) for s in sys.argv[5].split(",")]
    seed0 = int(sys.argv[6])
    jobs = [(seed0 + i, p, L, obj, starts, steps, budget) for i, (p, L) in enumerate(pairs)]
    t0 = time.time()
    out = []
    with Pool(4) as pool:
        for p, L, val, line in pool.imap_unordered(job, jobs):
            print(line, flush=True)
            out.append((val, p, L))
    out.sort(reverse=True)
    print("\nSUMMARY obj %s: worst %s ; values > 1: %s ; %.0fs" % (obj, out[:3], [o for o in out if o[0] > 1], time.time() - t0))
