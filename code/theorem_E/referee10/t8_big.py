# One very large instance for Lemmas 9.12/9.13: P = primes <= 47, M just above 3*5*...*23 = 111546435,
# so that sets D with 8 elements and min D = 3 occur (and 2,4,6-element sets with large L_D).
import time, sys
import numpy as np
from ref_common import primes_upto
from t2_LU import Inst
sys.setrecursionlimit(10000)
T0 = time.time()
allpr = primes_upto(20_000_000)
for M, P in [(111546435 + 1234, [p for p in allpr if p <= 47]), (30_000_000, [p for p in allpr if p <= 200])]:
    I = Inst(P, M, allpr)
    lam = I.Lam(M, I.n)
    r = I.U_and_injection(True)
    ok = (0 <= lam <= r['U'] <= I.z2) and r['images'] == r['U'] and not (r['bad_V'] or r['bad_img'] or r['dup'])
    print('M', M, '|P|', len(P), 'Lam', lam, 'U', r['U'], 'z2', I.z2, 'numD', r['numD'], 'max|D|', r['maxsize'],
          'minVslack', r['minVslack'], 'OK' if ok else 'FAIL', 'time', round(time.time() - T0, 1), flush=True)
    del I
