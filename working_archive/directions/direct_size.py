"""Independent check of the size up-set counts beyond L/X = p^2, with no Phi and no binning:
compute the p-smooth part of every i <= L directly, then
  S = #{u <= L : u not p-smooth, m_p(u) > X},  H = 1 + #{i <= a : m_p(i) > X} + #{i <= a' : m_p(i) > X}
(centred window model m_p(N +- i) = m_p(i), checked on real integers in settle_M/validate.py), and
compare with dirlib at two values of delta.
usage: python direct_size.py p L"""
import sys, math, json
import numpy as np
from dirlib import Group, primes_upto

p = int(sys.argv[1]); L = int(float(sys.argv[2]))
i = np.arange(1, L + 1, dtype=np.int64)
rest = i.copy()
for q in primes_upto(p - 1).tolist():
    while True:
        d = (rest % q == 0)
        if not d.any():
            break
        rest[d] //= q
m = i // rest  # p-smooth part
nonsmooth = rest > 1
a = (L - 1) // 2; a2 = L - 1 - a
ms_sorted = np.sort(m[nonsmooth])
ha = np.sort(m[:a]); hb = np.sort(m[:a2])
gs = {d: Group(p, L, d, {}) for d in (1e-4, 1e-5)}
for g in gs.values():
    g.set_split(0.5)
for x0 in np.geomspace(2 * p, float(p) ** 4, 25):
    X = L / x0
    S = ms_sorted.size - np.searchsorted(ms_sorted, X, side="right")
    H = 1 + (ha.size - np.searchsorted(ha, X, side="right")) + (hb.size - np.searchsorted(hb, X, side="right"))
    rec = dict(p=p, L=L, x0=float("%.4g" % x0), u=round(math.log(x0) / math.log(p), 3), S=int(S), H=int(H),
               frac=float("%.5g" % ((S - H) / S)) if S else None)
    for d, g in gs.items():
        Se, He = g.size_upset(X)
        rec["frac_eng_%g" % d] = float("%.5g" % ((Se - He) / Se)) if Se else None
    print(json.dumps(rec), flush=True)
