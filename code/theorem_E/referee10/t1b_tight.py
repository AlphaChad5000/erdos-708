# How sharp is Theorem D?  All subsets of primes <= 29 with product <= 1e5, every M in 1..400, every x.
import itertools, math, numpy as np
from ref_common import primes_upto, omega_arr, Lam_def, U_def
base = primes_upto(29)
cases = tightL = tight0_z2pos = lam_pos = 0
ex = []
exU = []
worst = (0,)
for k in range(1, len(base) + 1):
    for P in itertools.combinations(base, k):
        N = math.prod(P)
        if N > 100000:
            continue
        Mmax = 400
        w = omega_arr(P, N + Mmax)
        cs = np.zeros(N + Mmax + 1, dtype=np.int64)
        np.cumsum(np.maximum(w[1:].astype(np.int32) - 1, 0), out=cs[1:])
        g = np.cumsum(np.maximum(w[:Mmax + 1].astype(np.int64) - 2, 0))
        z2c = np.cumsum((w[:Mmax + 1] >= 2).astype(np.int64)); 
        for M in range(1, Mmax + 1):
            mn = int((cs[M:M + N] - cs[0:N]).min()) - int(g[M])
            z2 = int(z2c[M]) - int(w[0] >= 2)
            lam = Lam_def(M, P)
            cases += 1
            if lam > 0:
                lam_pos += 1
                if mn == z2 - lam:
                    tightL += 1
                    if len(ex) < 6:
                        ex.append((P, M, mn, z2, lam))
                    if lam > worst[0]:
                        worst = (lam, P, M, mn, z2)
            if mn == 0 and z2 > 0:
                tight0_z2pos += 1
            assert mn >= z2 - lam and (z2 == 0 or mn >= 1)
print('cases', cases, 'with Lambda>0:', lam_pos, 'of which bound attained exactly:', tightL)
print('cases with min Delta = 0 but z2 > 0:', tight0_z2pos)
print('examples (P, M, minDelta, z2, Lambda):', ex)
print('largest Lambda with equality:', worst)
