"""Scan the size up-sets {m_p > X}, X = L // t, for the `hyb` rule (weight 1 above p,
z_p small): hosts H vs sources S_hyb = S - (Psi(L//p) - Psi(X)).  Exact (settle_M counter).
python hyb_scan.py p L tmin tmax nsteps
"""
import os, sys, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'settle_M'))
from sympy import primerange
from centred_psi import PsiCounter

p, L = int(sys.argv[1]), int(float(sys.argv[2]))
tmin, tmax, nsteps = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
assert tmax < p * p
a = (L - 1) // 2
a2 = L - 1 - a
c = PsiCounter(p, L, k1=11, verbose=False)
rs_all = list(primerange(p, tmax + 2))
worst = None
for i in range(nsteps):
    t = round(tmin * (tmax / tmin) ** (i / max(1, nsteps - 1)))
    X = L // t
    PX = c.psi(X)
    rs = [r for r in rs_all if r <= L // X]

    def G(y):
        return max(c.psi(y) - PX, 0) + sum(max(c.psi(y // r) - PX, 0) for r in rs)
    S = sum(max(c.psi(L // r) - PX, 0) for r in rs)
    H = G(a) + G(a2) + 1
    rp = max(c.psi(L // p) - PX, 0)
    Sh = S - rp
    line = f't={t:6d}  H-S(M)={H - S:>16,}  H-S(hyb)={H - Sh:>16,}'
    print(line, flush=True)
    if worst is None or H - Sh < worst[0]:
        worst = (H - Sh, t)
print('worst H - S_hyb over the scan:', f'{worst[0]:,}', 'at t =', worst[1])
