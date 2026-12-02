"""Exact check for the `hyb` rule at the certified (M) counterexamples.

With weight 1 on the primes above p and z_p small, the `hyb` sources of group (p, 1)
are the (M) sources minus those whose rough cofactor is a power of p.  For L/X < p^2
the cofactor is 1 or a single prime r >= p, so the removed sources are exactly the
r = p term  Psi(L // p) - Psi(X).  `hyb` survives a certified case iff that term
exceeds the certified shortfall S - H.

Uses the exact meet-in-the-middle counter of ../settle_M (same split k1 as certify).
python hyb_check.py
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'settle_M'))
from centred_psi import PsiCounter

CASES = [  # p, L, t, certified shortfall S - H (settle_M/NOTES.md, restricted_M/)
    (101, 10 ** 19, 1212, 122_240_591),
    (113, 3 * 10 ** 18, 1356, 196_903_489),
    (113, 10 ** 19, 1356, 1_888_244_167),
    (151, 10 ** 19, 1963, 9_747_050_893),
]

for p, L, t, short in CASES:
    X = L // t
    c = PsiCounter(p, L, k1=11, verbose=False)
    term = c.psi(L // p) - c.psi(X)
    print(f'p={p} L={L:.0e} t={t}: r=p term Psi(L/p)-Psi(X) = {term:,}  vs shortfall {short:,}'
          f'  -> hyb {"survives" if term > short else "still fails"} (margin {term - short:,})',
          flush=True)
