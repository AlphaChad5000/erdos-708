"""Independent brute-force recount of the worst group found by wlib for one instance.
python verify_fail.py  -> HS P0=20 P1=200, M=1e5, the random window of wtest compare seed 1"""
import math, random, sys
from wlib import Instance, primes_upto, order_decreasing_weight
import wtest

M = 10 ** 5
rng = random.Random(1)
# replay the rng exactly as wtest.compare does up to the HS P0=20 random window
fams = []
for X in [M ** 0.3, M ** 0.4, M ** 0.5]:
    for P in [30, 60, 120]:
        if X >= P:
            fams.append(None)
names_before = len(fams)
x = None
for k in range(names_before):
    rng.randrange(10 ** 40)          # each earlier family drew one random window
x = rng.randrange(10 ** 40)          # HS P0=20 P1=200 random window
Z = wtest.fam_hs(20, 200, M ** 0.45)
D = wtest.D
inst = Instance(Z, D, M, x)
order = order_decreasing_weight(inst.Z, 'dec')
recs, tot = inst.groups(order, 'tail')
bad = sorted([r for r in recs if r['worst'] and r['worst'][0] < 0], key=lambda r: r['worst'][0])
print('failing groups (p, j, L, worst=(gap, T, H, S), integrated win-kept):')
for r in bad[:8]:
    print(' ', r['p'], r['j'], r['L'], r['worst'], (r['win'] - r['kept']) / D)
r = bad[0]
p, j, L = r['p'], r['j'], r['L']
gap, T, Hc, Sc = r['worst']
pos = {q: i for i, q in enumerate(order)}
Hs = [q for q in Z if Z[q] > 0 and pos[q] < pos[p]]
Ts = [q for q in Z if Z[q] > 0 and pos[q] > pos[p]]


def v(n, q):
    c = 0
    while n % q == 0:
        n //= q
        c += 1
    return c


def wH(n):
    return sum(Z[q] * v(n, q) for q in Hs)


pj = p ** j
Hb = sum(1 for b in range(x + 1, x + M + 1) if b % pj == 0 and wH(b // pj) > T)
Sb = 0
for u in range(1, L + 1):
    if wH(u) > T and (v(u, p) + 1) * Z[p] + sum(Z[q] * v(u, q) for q in Ts) > D:
        Sb += 1
print('brute force for group', p, j, 'T =', T, ': hosts', Hb, 'sources', Sb, 'gap', Hb - Sb,
      '| wlib:', Hc, Sc)
print('H-primes:', Hs[:10], '...', len(Hs), ' T-primes:', len(Ts))
