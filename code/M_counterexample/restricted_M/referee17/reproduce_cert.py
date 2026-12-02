"""Referee 17: reproduce the certified counts with my own exact counter (exact_psi.py)."""
import sys, time, json
from exact_psi import ExactPsi, exact_SHA

cases = {
    "113_3e18": (113, 3 * 10 ** 18, 1356, dict(S=214941171975, H=214744268486, A=36072060471)),
    "151_1e19": (151, 10 ** 19, 1963, dict(S=1083444127443, H=1073697076550, A=161398270695)),
    "113_1e19": (113, 10 ** 19, 1356, dict(S=333671734855, H=331783490688, A=54571187250)),
}
for name in sys.argv[1:]:
    p, L, t, ref = cases[name]
    t0 = time.time()
    c = ExactPsi(p, L, cap1=1.5e8)
    out, secs = exact_SHA(c, L, [t])
    r = out[t]
    agree = all(r[k] == ref[k] for k in ("S", "H", "A"))
    print(json.dumps(dict(case=name, p=p, L=str(L), t=t, X=r["X"], S=r["S"], H=r["H"], A=r["A"],
                          H_minus_S=r["H"] - r["S"], frac=(r["S"] - r["H"]) / r["S"],
                          agrees_with_certified=agree, secs=round(time.time() - t0, 1))), flush=True)
    del c
