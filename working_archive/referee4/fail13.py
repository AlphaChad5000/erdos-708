# With 13 added: tally the signatures of all failures of the construction.
import random
from collections import Counter
from reflib import *
from smooth_big import windows_for
P = [2, 3, 5, 7, 11, 13]
rng = random.Random(5)
sig = Counter(); nwin = 0; nfail = 0
for M in list(range(13, 700)) + [rng.randrange(700, 20000) for _ in range(150)]:
    sm = smooth_numbers(P, M)
    for label, x in windows_for(M, P, sm, rng, nrand=2, ncent=3, ncof=6):
        nwin += 1
        try:
            check_construction(P, sm, x, M)
        except ConstructionFailure as e:
            nfail += 1
            a = e.args[0]
            if a[0].startswith("no free host"):
                _, lvl, prime, lo, hi, nX = a
                sig[("no free host", "level", lvl, "prime", prime, "subwindow size", hi - lo + 1, "|X'|", nX)] += 1
            else:
                sig[a[0]] += 1
print("windows", nwin, "construction failures", nfail)
for k, v in sig.items():
    print(v, k)
