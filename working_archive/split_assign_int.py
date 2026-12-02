import sys, time, random
from split_assign import *
rng = random.Random(int(sys.argv[1]))
lo, hi, reps = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
for M in range(lo, hi + 1):
    res = []
    for rep in range(reps):
        x = tight_shift(M, rng)
        A = list(range(2, M + 1))
        t0 = time.time()
        ok = integral_feasible(A, x, coprime=True, time_limit=60)
        res.append(ok)
        if ok is False:
            print("   INTEGRAL INFEASIBLE: M =", M, "x =", x)
    print(f"M={M}: integral split assignment on A=[2,M], tight windows: {res.count(True)} feasible, {res.count(False)} infeasible, {res.count(None)} undecided")
    sys.stdout.flush()
