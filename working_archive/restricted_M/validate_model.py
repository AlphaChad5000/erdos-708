"""Compare the saddle-point model with the exact centred-window profiles logged in settle_M/."""
import json, math, ast, sys, os, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ht_model import centred, HT
here = os.path.dirname(os.path.abspath(__file__))
rows = []
for f in sorted(glob.glob(os.path.join(here, "..", "settle_M", "push_*.log"))) + \
         sorted(glob.glob(os.path.join(here, "..", "settle_M", "push_*console.log"))):
    for line in open(f, encoding="utf-8", errors="replace"):
        line = line.strip()
        if line.startswith("{") and '"profile"' in line:
            rows.append(json.loads(line))
seen = set(); hts = {}
print(f"{'p':>4} {'L':>6} {'t*':>6} {'exact E/A':>10} {'model E/A':>10} {'diff':>8}   max|diff| over t")
for r in rows:
    key = (r["p"], r["L"])
    if key in seen: continue
    seen.add(key)
    p = r["p"]; L = float(r["L"])
    prof = {int(k): v for k, v in r["profile"].items()}
    ts = sorted(prof)
    ht = hts.setdefault(p, HT(p))
    out, _ = centred(p, math.log(L), ts, ht)
    m = {int(o["t"]): o["EA"] for o in out}
    tb = r["best_t"]
    md = max(abs(m[t] - prof[t]) for t in ts)
    print(f"{p:>4} {r['L']:>6} {tb:>6} {prof[tb]:>10.4f} {m[tb]:>10.4f} {m[tb]-prof[tb]:>8.4f}   {md:.4f}")
