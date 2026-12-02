"""For each prime p: smallest L (model) at which the centred up-set violates Hall, and the size there."""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extrapolate import best
from ht_model import HT, primes_below
taus = [x / 2 for x in range(4, 81)]          # tau = 2.0 .. 40.0 step 0.5
ps = [int(q) for q in primes_below(int(sys.argv[2]) + 1) if q >= int(sys.argv[1])]
for p in ps:
    ht = HT(p)
    f = lambda l: best(p, l, ht, taus=taus)["frac"]
    lo, hi = 12.0, 12.0
    while f(hi) <= 0:
        lo, hi = hi, hi + 2
        if hi > 80: break
    if hi > 80:
        print(json.dumps({"p": p, "onset": None})); continue
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0: hi = mid
        else: lo = mid
    r = best(p, hi, ht, taus=taus)
    print(json.dumps({"p": p, "onset_log10L": round(hi, 3), "tau": r["tau"], "log10_S": round(r["log10_S"], 3),
                      "log10_cube": round((math.log10(p) + hi - math.log10(8)) / 3, 2)}), flush=True)
