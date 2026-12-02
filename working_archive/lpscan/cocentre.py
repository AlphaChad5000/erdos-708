"""cocentre.py -- is a window whose prime 'centres' all coincide the worst case for the hinge sum?
Any window of length M is described, for the primes that matter, by the position c_r of its element with the largest
r-adic valuation: the element at position i has v_r = v_r(i - c_r), and the centre itself has valuation
e_r = 1 + (largest valuation among the others).  S(c) = sum_i (W(i) - 1)^+,  W(i) = sum_r z_r v_r(position i).
Compare  min over all tuples (c_r)  with  min over tuples with all c_r equal ('co-centred').
Usage: python cocentre.py seed ntrials Mmax"""
import sys, random, itertools, numpy as np
rnd = random.Random(int(sys.argv[1])); NT = int(sys.argv[2]); MMAX = int(sys.argv[3])
def val(n, r):
    k = 0
    while n % r == 0: n //= r; k += 1
    return k
same = 0; diff = 0; worst = None; hingefail = 0
for _ in range(NT):
    M = rnd.randrange(6, MMAX + 1)
    P = sorted(rnd.sample([2, 3, 5, 7, 11, 13], rnd.choice([2, 3, 3, 4] if M <= 26 else [2, 3, 3])))
    z = [rnd.randrange(1, 11) / 10 for _ in P]
    prof = []                                             # prof[t][c-1] = vector of z_r * valuations over positions for centre c
    for r, zr in zip(P, z):
        rows = []
        for c in range(1, M + 1):
            v = np.array([val(abs(i - c), r) if i != c else 0 for i in range(1, M + 1)], dtype=float)
            v[c - 1] = v.max() + 1
            rows.append(zr * v)
        prof.append(rows)
    best_all = 1e18; best_co = 1e18
    for cs in itertools.product(range(M), repeat=len(P)):
        W = prof[0][cs[0]].copy()
        for t in range(1, len(P)): W += prof[t][cs[t]]
        s = np.maximum(W - 1, 0).sum()
        if s < best_all - 1e-9: best_all = s
        if len(set(cs)) == 1 and s < best_co - 1e-9: best_co = s
    lhs = sum(max(sum(zr * val(k, r) for r, zr in zip(P, z)) - 2, 0) for k in range(1, M + 1))
    if best_all < lhs - 1e-9: hingefail += 1
    if abs(best_all - best_co) < 1e-9: same += 1
    else:
        diff += 1
        if worst is None or best_co - best_all > worst[0]: worst = (round(best_co - best_all, 3), M, P, z, round(best_all, 3), round(best_co, 3), round(lhs, 3))
print("trials %d: co-centred windows attain the overall minimum in %d, not in %d; hinge inequality violated in %d" % (NT, same, diff, hingefail))
print("largest gap (co-centred minimum minus overall minimum, M, primes, weights, overall min, co-centred min, left side):", worst)
