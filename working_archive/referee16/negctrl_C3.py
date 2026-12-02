"""Negative controls for the [C3] check: weaken the bound and confirm the test sees failures."""
import numpy as np
from common16 import primes_upto, Segments, make_lambda
from lemmaH_exhaustive import min_window_counts
out = open("negctrl_C3.log", "w")
res = {"no_Lambda": 0, "Q_minus_1": 0, "true": 0, "Lambda_pos": 0}
for Q in [(2, 3, 5), (2, 3, 5, 7), (2, 3, 7), (3, 5, 7), (2, 5, 7, 11), (2, 3, 5, 7, 11)]:
    PQ = int(np.prod(Q)); lmax = min(2 * PQ, 3000)
    seg = Segments(list(Q), lmax + 2); Lam = make_lambda(seg); k = len(Q)
    f = np.ones(PQ + lmax + 2, dtype=np.int64); cc = np.arange(PQ + lmax + 2)
    for q in Q: f[cc % q == 0] = 0
    f[0] = 0
    mins = min_window_counts(f, PQ, lmax)
    for l in range(1, lmax + 1):
        z0 = seg.z0(l, k); lam = Lam(l, k)
        if lam > 0: res["Lambda_pos"] += 1
        if mins[l] < z0 - k - lam: res["true"] += 1
        if mins[l] < z0 - k: res["no_Lambda"] += 1
        if mins[l] < z0 - (k - 1) - lam: res["Q_minus_1"] += 1
s = f"failures: true bound {res['true']}, without Lambda {res['no_Lambda']}, with |Q|-1 {res['Q_minus_1']}; cases with Lambda>0: {res['Lambda_pos']}"
print(s); out.write(s + "\n"); out.close()
