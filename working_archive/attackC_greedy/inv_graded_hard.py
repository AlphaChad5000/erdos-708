"""INV-G on the hardest windows found in this folder (good rules and controls)."""
import gm
from inv_graded import worst_ratio
W = [(31, 30000, 40322013063519293270256116), (29, 20000, 6456654883975678730147),
     (23, 20000, 99549881253390372469), (13, 50000, 44730007660769294), (17, 650, 2972658)]
for p, L, x in W:
    inst = gm.Inst(p, L)
    w = inst.window(x)
    for r in ["small", "fewfut", "pressure", "maxfut", "exint:60" if 60 <= L // p else "maxdem"]:
        print(p, L, x, r, worst_ratio(w, r), flush=True)
