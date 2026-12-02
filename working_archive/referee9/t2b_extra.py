# extra: (i) cases with Delta_min = 0 and T(M) > 0 ; (ii) remark 3 identity z0 - z2 = L - sum floor(L/r) + sum (omega-2)^+
import itertools, random
import numpy as np
from math import prod
from lib9 import primes_upto, z_def, om
from t2_exhaustive import analyse

if __name__ == '__main__':
    pr = primes_upto(17)
    n0 = 0; n0T = 0; minT = None; cnt = 0
    for r in range(1, len(pr) + 1):
        for P in itertools.combinations(pr, r):
            if prod(P) > 40000:
                continue
            o = analyse((P, 400))
            d = o['dmin'][1:]; T = o['T'][1:]; sm = o['smin'][1:]
            cnt += len(d)
            n0 += int((d == 0).sum()); n0T += int(((d == 0) & (T > 0)).sum())
            m = T > 0
            if m.any():
                j = int(np.argmin(d[m])); rec = (int(d[m][j]), P, int(np.nonzero(m)[0][j]) + 1, int(sm[m][j]), int(T[m][j]))
                if minT is None or rec[0] < minT[0]:
                    minT = rec
            assert (d >= 0).all() and (o['Bopt'][1:] <= d).all() and not o['pair_viol']
    print('sets with prod<=40000 from primes<=17, M<=400: (P,M) cases', cnt, '; Delta_min=0 in', n0, 'cases, of which with T(M)>0:', n0T)
    print('smallest Delta_min among cases with T(M)>0: (Delta_min, P, M, min window sum, T) =', minT)
    rnd = random.Random(3); pool = primes_upto(100); bad = 0; n = 0
    for it in range(20000):
        Q = rnd.sample(pool, rnd.randint(0, 8)); L = rnd.randint(1, 400)
        z0, z1, z2 = z_def(L, Q)
        rhs = L - sum(L // r for r in Q) + sum(max(om(u, Q) - 2, 0) for u in range(1, L + 1))
        n += 1
        if z0 - z2 != rhs or z0 - z2 < L - sum(L // r for r in Q):
            bad += 1
    print('remark-3 identity checks', n, 'bad', bad)
