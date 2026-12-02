"""Hill-climb over window positions to maximise an objective.

Objectives (all are 'ratios'; > 1 means failure):
  RULE        rho = max over classes m of X_m / (Psi(L//m) + eps_m) for the greedy
              with that rule (X_m = multiples of m taken by larger non-multiple
              classes; the greedy fails at m exactly when this exceeds 1)
  crude       the crude bound (CB) of crude.py
The window is parametrised by its residues x mod r^{a_r} (r < p, r <= L/p).

  python climb.py SEED P L OBJ STARTS STEPS
"""
import random, sys, time
import numpy as np
import gm
from crude import crude


def residues(inst, x):
    return [x % (r ** a) for r, a in zip(inst.primes, inst.a)]


def rho(inst, w, rule, rng):
    g = gm.greedy(w, rule, rng=rng, record=True)
    mult = w.D @ w.S
    ell = inst.L // np.array(inst.ms)
    eps = mult - ell
    allow = inst.Psi[ell] + eps
    mg = np.array(g['margins'])
    X = allow - mg
    r = X / allow
    i = int(np.argmax(r))
    return float(r[i]), inst.ms[i], int(X[i]), int(allow[i]), g['unserved']


def objective(inst, w, obj, rng):
    if obj == "crude":
        r = crude(inst, w)
        return r + (0,)
    if obj == "noorder":
        from treegreedy import best_order_value
        v = best_order_value(w)
        return (1.0 - v / 10.0, None, int(v), 0, 0)     # > 1 iff no order works
    if obj == "rcb":
        from rcb import rcb
        return rcb(w) + (0,)
    if obj == "exc":
        from exc import exc_objective
        return exc_objective(w)
    if obj == "crudeR":
        r = crude(inst, w, True)
        return r + (0,)
    return rho(inst, w, obj, rng)


def climb(inst, obj, rng, steps, x0, budget=None):
    t0 = time.time()
    res = residues(inst, x0)
    w = inst.window(gm.x_from_residues(inst, res))
    best = objective(inst, w, obj, rng)
    cur = best
    bestres = list(res)
    for s in range(steps):
        if budget is not None and time.time() - t0 > budget:
            break
        new = list(res)
        for _ in range(1 if rng.random() < 0.7 else 2):
            j = rng.randrange(inst.k)
            r, a = inst.primes[j], inst.a[j]
            q = r ** a
            if rng.random() < 0.5:
                new[j] = rng.randrange(q)
            else:
                new[j] = (new[j] + rng.choice([-1, 1]) * rng.randrange(1, max(2, min(q, 20)))) % q
        w2 = inst.window(gm.x_from_residues(inst, new))
        val = objective(inst, w2, obj, rng)
        if val[0] >= cur[0] or rng.random() < 0.02:
            res, cur = new, val
            if val[0] > best[0]:
                best, bestres = val, list(new)
    return best, gm.x_from_residues(inst, bestres)


def run(seed, P, L, obj, starts, steps, verbose=True, budget=None):
    rng = random.Random(seed)
    inst = gm.Inst(P, L)
    t0 = time.time()
    overall = None
    for st in range(starts):
        x0 = [gm.random_x(rng), gm.hostile_x(inst, rng, mode=rng.randrange(3)),
              gm.centred_x(inst, rng, rng.choice([0, 2, 5]))][st % 3]
        best, x = climb(inst, obj, rng, steps, x0, None if budget is None else budget / starts)
        if overall is None or best[0] > overall[0][0]:
            overall = (best, x)
    (b, x) = overall
    w = inst.window(x)
    mf = gm.maxflow(w) if b[0] > 1 else None
    line = ("p %d L %d obj %s: best %.3f class %s X %d allow %d unserved %d; x = %d; maxflow %s / %d; %.0fs"
            % (P, L, obj, b[0], b[1], b[2], b[3], b[4], x, mf, gm.total_demand(inst), time.time() - t0))
    if verbose:
        print(line, flush=True)
    return b, x, line


if __name__ == "__main__":
    seed, P, L = map(int, sys.argv[1:4])
    run(seed, P, L, sys.argv[4], int(sys.argv[5]), int(sys.argv[6]))
