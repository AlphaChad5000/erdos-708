"""Log direction at p = 113, L = 1e60 against referee 17's lattice / saddle-point values
(big_cases.log: frac at tau = 2,4,...,30; frac* = 0.1556 at tau* = 4.903)."""
import sys, json, time
from dirlib import Phi, Group

p, L = 113, 1e60
delta = float(sys.argv[1]) if len(sys.argv) > 1 else 5e-4
t0 = time.time()
phi = Phi(p, L)
t1 = time.time()
g = Group(p, L, delta, {}, phi=phi)
g.set_split(0.5)
taus = [2, 4, 4.903, 6, 8, 10, 12, 16, 20, 30]
fr = g.size_curve(taus)
ref = {2: -1.2444, 4: 0.1294, 4.903: 0.1556, 6: 0.1527, 8: 0.1365, 10: 0.1156, 12: 0.0986, 16: 0.0716, 20: 0.0522, 30: 0.0223}
for t, f in zip(taus, fr):
    print(json.dumps(dict(tau=t, frac=round(f, 5), referee17=ref[t], diff=round(f - ref[t], 5))))
print(json.dumps(dict(delta=delta, phi_build_s=round(t1 - t0, 1), total_s=round(time.time() - t0, 1))))
