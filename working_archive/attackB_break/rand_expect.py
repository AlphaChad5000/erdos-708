"""Expected (HS) fraction rho for a uniformly random window position (exact expectation):
E[H] = L * (1 - c_p * sum_{m <= X smooth} 1/m), c_p = prod_{q<p}(1-1/q).
  python rand_expect.py p L1,L2,.. t1,t2,..
"""
import sys, math
import numpy as np
import mlib
p = int(sys.argv[1]); Ls = [int(v) for v in sys.argv[2].split(',')]; ts = [float(v) for v in sys.argv[3].split(',')]
qs = mlib.primes_below(p)
cp = 1.0
for q in qs: cp *= (1 - 1/q)
for L in Ls:
    sd = mlib.SourceData(p, L)
    sm = sd.smooth_sorted  # smooth <= L
    inv = np.cumsum(1.0 / sm)
    out = []
    for t in ts:
        X = L / t
        k = np.searchsorted(sm, X, side='right')   # smooth m <= X
        EH = L * (1 - cp * (1 + (inv[k-1] - 1.0 if k>0 else 0)))  # note 1 is smooth: sm starts at... 
        # careful: sm includes 1? smooth flag of 1 is True (mp[1]==1)
        EH = L * (1 - cp * (inv[k-1] if k > 0 else 0.0))
        H0 = L - sum(int(sd.Phi[L // int(m)]) for m in sm[:k])
        A = len(sm) - k
        out.append('t=%g rho_rand=%.3f' % (t, (H0 - EH) / A))
    print('p=%d L=%d ' % (p, L) + '  '.join(out), flush=True)
