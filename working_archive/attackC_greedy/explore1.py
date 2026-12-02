"""Quick exploration: which rules fail on random / hostile / centred windows."""
import random, sys, time
import gm

seed = int(sys.argv[1]); N = int(sys.argv[2])
rng = random.Random(seed)
Ps = [p for p in gm.primes_upto(41) if p >= 5]
Ls = [200, 500, 1000, 2000, 5000, 10000]
fails = {r: 0 for r in gm.RULES}
first = {r: None for r in gm.RULES}
mfbad = 0
t0 = time.time()
for it in range(N):
    p = rng.choice(Ps); L = rng.choice(Ls)
    if L < 3 * p: continue
    inst = gm.Inst(p, L)
    kind = it % 4
    if kind == 0: x = gm.random_x(rng)
    elif kind == 1: x = gm.hostile_x(inst, rng, mode=rng.randrange(3))
    elif kind == 2: x = gm.centred_x(inst, rng, rng.choice([0, 1, 3, 10]))
    else:
        # hostile for J/n for a random class n: x = n*y with y hostile for L//n
        n = rng.choice(inst.ms[len(inst.ms)//3:])
        ell = L // n
        sub = gm.Inst(p, max(ell, p))
        y = gm.hostile_x(sub, rng, ell=ell, mode=rng.randrange(3)) if sub.k else rng.randrange(10**6)
        x = n * y + rng.choice([0, 0, rng.randrange(n)])
    w = inst.window(x)
    anyfail = False
    for r in gm.RULES:
        g = gm.greedy(w, r, rng=rng)
        if g['unserved']:
            anyfail = True
            fails[r] += 1
            key = (L, p)
            if first[r] is None or key < first[r][:2]:
                first[r] = (L, p, x, g['first_fail'], g['unserved'], kind)
    if anyfail:
        if gm.maxflow(w) != gm.total_demand(inst):
            mfbad += 1
            print("(M) FAILS?!", p, L, x)
print("seed", seed, "N", N, "time %.0f" % (time.time() - t0))
print("fails", fails)
for r in gm.RULES:
    print(r, first[r])
print("maxflow shortfalls", mfbad)
