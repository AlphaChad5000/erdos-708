import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extrapolate import best
from ht_model import HT
P = [int(v) for v in sys.argv[1].split(",")]
LL = [float(v) for v in sys.argv[2].split(",")]
for p in P:
    ht = HT(p); t0 = time.time()
    for l in LL:
        r = best(p, l, ht)
        print(json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()}), flush=True)
    print(f"# p={p} done in {time.time()-t0:.1f}s", flush=True)
