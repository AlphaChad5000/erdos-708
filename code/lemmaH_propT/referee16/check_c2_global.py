"""[C2], Step 1 form, for every integer n <= N at once: (w(n)-1)^+ = sum_i ell(sigma_{i-1}, z_{r_i}),
and the 'j-th copy' formula sigma_{i-1} = w_{<p}(n) + (j-1) z_p, for random weights.
This is the per-integer identity behind the [C2] sum (and behind the global term arrays of
propT_check.py). Weights are multiples of 2^-20, so float64 arithmetic is exact and the comparison
is exact (with arbitrary doubles the global cumulative sums lose about 1e-9 to cancellation).
usage: python check_c2_global.py N NWEIGHTS
"""
import sys
import numpy as np
from propT_lib import Entries, ell

N = int(sys.argv[1])
NW = int(sys.argv[2])
rng = np.random.default_rng(11)
E = Entries(N)
out = open(f"check_c2_global_{N}_{NW}.log", "w")
bad = 0
bad_copy = 0
maxerr = 0.0
for it in range(NW):
    z = np.zeros(N + 1)
    kind = it % 3
    for q in E.primes:
        if kind == 0:
            z[q] = rng.random()
        elif kind == 1:
            z[q] = rng.choice([0, 0.25, 0.5, 0.75, 1.0])
        else:
            z[q] = 1.0 if rng.random() < 0.5 else rng.random() * 0.3
    z = np.round(z * 2 ** 20) / 2 ** 20  # dyadic: exact float arithmetic
    w = E.w_all(z)
    zq = z[E.q]
    cs = np.cumsum(zq)
    excl = cs - zq
    sigma = excl - excl[E.start[E.n]]
    term = ell(sigma, zq)
    lhs = np.maximum(w - 1.0, 0.0)
    lhs[0] = 0.0
    lhs[1] = 0.0
    rhs = np.bincount(E.n, weights=term, minlength=N + 1)
    err = np.abs(lhs - rhs).max()
    maxerr = max(maxerr, err)
    if err != 0:
        bad += 1
    # j-th copy formula on a sample of entries: sigma = w_{<p}(n) + (e-1) z_p
    idx = rng.integers(0, E.n.size, 20000)
    for i in idx[:2000]:
        n = int(E.n[i]); p = int(E.q[i]); e = int(E.e[i])
        s0 = E.start[n]; s1 = E.start[n + 1]
        wlt = sum(z[int(E.q[k])] for k in range(s0, s1) if E.q[k] < p)
        if sigma[i] != wlt + (e - 1) * z[p]:
            bad_copy += 1
s = (f"[C2] Step 1 for every n <= {N}, {NW} weights: failures {bad} (max abs error {maxerr:.2e}); "
     f"j-th copy formula on {NW * 2000} sampled entries: failures {bad_copy}")
print(s)
out.write(s + "\n")
out.close()
