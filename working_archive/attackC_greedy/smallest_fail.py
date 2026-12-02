"""Smallest failing L (for each p) of each greedy rule, over random/hostile windows.

  python smallest_fail.py SEED NPER LMIN LMAX PMAX [rules]
For each L in a sparse grid and each prime 5 <= p <= min(PMAX, L/3), NPER windows
of four kinds (random, hostile, centred, hostile for J/n).  Prints, for each rule,
the failures found ordered by L.  Every failure is checked against max flow.
"""
import random, sys, time
import gm

seed, NPER, LMIN, LMAX, PMAX = map(int, sys.argv[1:6])
rules = sys.argv[6].split(",") if len(sys.argv) > 6 else gm.RULES
rng = random.Random(seed)
Ps = [p for p in gm.primes_upto(PMAX) if p >= 5]
found = {r: [] for r in rules}
t0 = time.time()
L = LMIN
nwin = 0
while L <= LMAX:
    for p in Ps:
        if 3 * p > L:
            continue
        inst = gm.Inst(p, L)
        for it in range(NPER):
            kind = it % 4
            if kind == 0: x = gm.random_x(rng)
            elif kind == 1: x = gm.hostile_x(inst, rng, mode=rng.randrange(3))
            elif kind == 2: x = gm.centred_x(inst, rng, rng.choice([0, 1, 3, 10]))
            else:
                n = rng.choice(inst.ms[len(inst.ms) // 3:])
                ell = L // n
                sub = gm.Inst(p, max(ell, p))
                y = gm.hostile_x(sub, rng, ell=ell, mode=rng.randrange(3)) if sub.k else rng.randrange(10 ** 6)
                x = n * y + rng.choice([0, 0, rng.randrange(n)])
            w = inst.window(x)
            nwin += 1
            fl = False
            for r in rules:
                if len(found[r]) >= 5 and found[r][-1][0] <= L:
                    continue
                g = gm.greedy(w, r, rng=rng)
                if g['unserved']:
                    fl = True
                    found[r].append((L, p, x, g['first_fail'], g['unserved'], kind))
            if fl and gm.maxflow(w) != gm.total_demand(inst):
                print("(M) FAILS?!", p, L, x, flush=True)
    L = int(L * 1.08) + 1
print("seed %d windows %d time %.0f" % (seed, nwin, time.time() - t0))
for r in rules:
    f = sorted(found[r])[:5]
    print(r, len(found[r]), f)
