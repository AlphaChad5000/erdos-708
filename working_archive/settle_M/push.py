"""Push the exact centred-window computation to large L.  Usage: python push.py p L1,L2,... [cap1]"""
import sys, json, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from centred_psi import centred_profile, PsiCounter
p = int(sys.argv[1])
Ls = [int(float(v)) for v in sys.argv[2].split(",")]
cap1 = float(sys.argv[3]) if len(sys.argv) > 3 else 1.5e8
# threshold grid t = L/X: from p up to just below p^2 (the formula needs t < p^2)
grid = sorted(set([int(p * f) for f in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 25, 30, 40, 60)
                   if p * f < p * p]))
for L in Ls:
    t0 = time.time()
    res, c = centred_profile(p, L, grid, cap1=cap1)
    best = max(grid, key=lambda t: res[t][2])
    row = {"p": p, "L": f"{L:.0e}", "best_t": best, "best_E_over_A": round(res[best][2], 5),
           "E": res[best][0], "A": res[best][1], "k1": c.k1, "n_S1": int(c.S1.size), "n_S2": int(c.S2.size),
           "secs": round(time.time() - t0, 1),
           "profile": {t: round(res[t][2], 4) for t in grid}}
    print(json.dumps(row), flush=True)
    del c
