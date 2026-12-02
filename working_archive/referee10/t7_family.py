# Family P = primes in (y, 2y], M = 4y^2 : U/z2 -> 1 (referee's own observation); test Lemma 9.13 and Theorem D there.
import random, time, sys
import numpy as np
from ref_common import primes_upto
from t2_LU import Inst
import t4_adv
allpr = primes_upto(2_100_000)
t4_adv.ALLPR = allpr
rng = random.Random(5)
for y in [10, 30, 100, 250, 500, 700]:
    for M in [4 * y * y, 4 * y * y - 1, 2 * y * y + 3, 6 * y * y + 1]:
        P = [p for p in allpr if y < p <= 2 * y]
        I = Inst(P, M, allpr)
        lam = I.Lam(M, I.n)
        r = I.U_and_injection(True)
        assert 0 <= lam <= r['U'] <= I.z2 and r['images'] == r['U'] and not (r['bad_V'] or r['bad_img'] or r['dup'])
        print(f'y={y} M={M} |P|={len(P)} Lam={lam} U={r["U"]} z2={I.z2} U/z2={r["U"]/max(I.z2,1):.4f} z2-Lam={I.z2-lam}', flush=True)
agg = dict(inst=0, windows=0, viol=0, viol_om=0, viol_D=0, internal=0, id91=0, l92=0, trial_checked=0,
           minratio=(float('inf'),), minratio100=(float('inf'),), mindiff=(10 ** 18,), min_om_over_boundD=(float('inf'),))
for y in [10, 30, 100, 250]:
    P = [p for p in allpr if y < p <= 2 * y]
    for M in [4 * y * y, 6 * y * y + 1, 9 * y * y * y + 5 if y <= 30 else 16 * y * y]:
        t4_adv.attack(P, M, rng, 10, 8, f'({y},{2*y}]', agg, verify_trial=True)
print(agg)
