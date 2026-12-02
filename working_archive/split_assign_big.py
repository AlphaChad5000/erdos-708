import sys, time, random
from split_assign import *
rng = random.Random(int(sys.argv[1]))
Ms = [int(v) for v in sys.argv[2].split(',')]
reps = int(sys.argv[3])
mode = sys.argv[4] if len(sys.argv) > 4 else 'all'
for M in Ms:
    for rep in range(reps):
        x = tight_shift(M, rng)
        if mode == 'all':
            A = list(range(2, M + 1))
        else:  # only elements with >= 3 distinct primes, plus M
            A = [a for a in range(2, M + 1) if len(factor(a)) >= 3] + [M]
        t0 = time.time()
        ok = fractional_feasible(A, x, coprime=True)
        print(f"M={M} mode={mode} n={len(set(A))} x mod 10^6={x % 10**6} feasible={ok} time={time.time()-t0:.1f}s")
        if not ok:
            print("   INFEASIBLE instance: x =", x)
        sys.stdout.flush()
