"""
Referee 17: the saddle-point model against exact counts.
For each (p, L): exact S, H, A by exact_psi.py at t = tau*p for a list of tau (and the profile maximiser
over integer t in the list), model values two ways (exact integer arguments; real arguments without
floors, as in the claim).  Reports E/A and frac = (S-H)/S, exact vs model, and the largest differences.
"""
import sys, json, math, time
import numpy as np
from exact_psi import ExactPsi, exact_SHA
from ht17 import model_profile, model_exactargs

ps = [int(v) for v in sys.argv[1].split(",")]
Ls = [int(float(v)) for v in sys.argv[2].split(",")]
taus = [2, 3, 4, 5, 6, 8, 10, 12, 15, 20]
worst = dict(EA_int=0, EA_real=0, frac_int=0, frac_real=0)
for p in ps:
    for L in Ls:
        ts = [tau * p for tau in taus]
        t0 = time.time()
        c = ExactPsi(p, L, cap1=1.5e8, verbose=False)
        ex, secs = exact_SHA(c, L, ts)
        del c
        mi = model_exactargs(p, L, ts)
        mr = model_profile(p, math.log(L), ts)
        for i, t in enumerate(ts):
            e = ex[t]; S, H, A = e["S"], e["H"], e["A"]
            EA = (S + A - H) / A; fr = (S - H) / S if S > 0 else float("nan")
            m = mi[t]; EAi = (m["S"] + m["A"] - m["H"]) / m["A"]; fri = (m["S"] - m["H"]) / m["S"] if m["S"] > 0 else float("nan")
            Sr, Hr, Ar = mr["S"][i], mr["H"][i], mr["A"][i]
            EAr = (Sr + Ar - Hr) / Ar; frr = (Sr - Hr) / Sr if Sr > 0 else float("nan")
            rec = dict(p=p, L="%.0e" % L, t=t, tau=t // p, S=S, H=H, A=A, EA=round(EA, 7), EA_model_int=round(EAi, 7),
                       EA_model_real=round(EAr, 7), dEA_int=EAi - EA, dEA_real=EAr - EA,
                       frac=fr, frac_model_int=fri, frac_model_real=frr,
                       dfrac_int=fri - fr, dfrac_real=frr - fr, S_ratio=m["S"] / S if S else None)
            for k1, k2 in (("EA_int", "dEA_int"), ("EA_real", "dEA_real"), ("frac_int", "dfrac_int"), ("frac_real", "dfrac_real")):
                v = rec[k2]
                if v == v:
                    worst[k1] = max(worst[k1], abs(v))
            print(json.dumps(rec), flush=True)
        print(f"# p={p} L={L:.0e} exact in {secs:.1f}s (total {time.time()-t0:.1f}s); running worst |diff| = {worst}", flush=True)
print("# FINAL worst |model - exact|:", json.dumps(worst))
