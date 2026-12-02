"""Self-test of lemmaH_exhaustive.py machinery against plain loops, and a negative control.

1. For a few H and all L <= 3*prod(H), recompute the min over x of #{c in (x, x+L]: H-div} with plain
   Python loops and compare with min_window_counts.
2. Negative control: the statement with the condition 'P+(u) >= p' dropped must FAIL somewhere
   (windows can contain fewer H-divisible numbers than [1, L]); this checks the test can see failures.
"""
import numpy as np
from lemmaH_exhaustive import min_window_counts
from common16 import factor_trial

out = open("selftest_lemmaH.log", "w")


def P_plus(u):
    return max(factor_trial(u)) if u > 1 else 1


bad = 0
neg_fail = 0
for H in [(2,), (3,), (2, 3), (2, 5), (3, 5), (2, 3, 5), (3, 7), (5, 7), (2, 3, 7), (2, 11), (3, 5, 7)]:
    P = int(np.prod(H))
    Lmax = 3 * P
    N = P + Lmax + 1
    f = np.zeros(N + 1, dtype=np.int64)
    for q in H:
        f[q::q] = 1
    f[0] = 0
    mins = min_window_counts(f, P, Lmax)
    p = max(H) + 1
    while any(p % d == 0 for d in range(2, p)):
        p += 1
    for L in range(1, Lmax + 1):
        m = min(sum(1 for c in range(x + 1, x + L + 1) if any(c % q == 0 for q in H)) for x in range(P))
        if m != mins[L]:
            bad += 1
        rhs = sum(1 for u in range(1, L + 1) if any(u % q == 0 for q in H) and P_plus(u) >= p)
        if m < rhs:
            bad += 1000
        rhs_neg = sum(1 for u in range(1, L + 1) if any(u % q == 0 for q in H))
        if m < rhs_neg:
            neg_fail += 1
msg = f"selftest: mismatches/failures {bad}; negative-control failures (expected > 0): {neg_fail}"
print(msg)
out.write(msg + "\n")
out.close()
