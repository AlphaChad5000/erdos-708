# Side experiment (not needed for the proof): how far is the theorem from failing?
# (1) Full Hall condition: does Gamma([2..M], I) have a matching saturating ALL of [2..M]?
# (2) Same search as c5 but with the neighbourhood bound raised from 23 to 30 / 40:
#     is there X with |N(X)| <= limit and |X| > |N(X)|?
import sys
import math
import random
import time
from engine import window_graph, matching_deficiency, check_window


def main(budget, seed):
    rnd = random.Random(seed)
    t0 = time.time()
    # (1a) exhaustive, all x in a full period, M <= 27
    tot = 0
    unsat = []
    for M in range(2, 28):
        per = math.lcm(*range(1, M // 2 + 1))
        for x in range(per):
            ks, nb = window_graph(M, x, limit=M)
            assert len(ks) == M - 1
            tot += 1
            if matching_deficiency(nb):
                unsat.append((M, x))
    print("(1a) full set [2..M], all x mod lcm(1..M/2), M<=27: %d windows, not saturable: %d %s" % (tot, len(unsat), unsat[:5]), flush=True)
    # (1b) random windows, M up to 600
    tot = 0
    unsat = []
    t1 = time.time()
    while time.time() - t1 < budget / 3:
        M = rnd.randint(28, 600)
        x = rnd.choice([rnd.randint(0, 10 ** 12), rnd.randint(0, 300), math.lcm(*range(1, 40)) * rnd.randint(1, 99) - rnd.randint(0, M)])
        ks, nb = window_graph(M, x, limit=M)
        tot += 1
        if matching_deficiency(nb):
            unsat.append((M, x))
    print("(1b) full set [2..M], random/aligned windows 28<=M<=600: %d windows, not saturable: %d %s" % (tot, len(unsat), unsat[:5]), flush=True)
    # (2) raised limits
    for limit in (30, 40):
        tot = 0
        res = {}
        t1 = time.time()
        while time.time() - t1 < budget / 3:
            M = rnd.randint(24, 500)
            x = rnd.choice([rnd.randint(0, 10 ** 12), rnd.randint(0, 300), math.lcm(*range(1, 40)) * rnd.randint(1, 99) - rnd.randint(0, M)])
            st, info = check_window(M, x, limit)
            tot += 1
            res[st] = res.get(st, 0) + 1
            if st == 'VIOL' and res[st] <= 3:
                print("   VIOLATOR with limit", limit, (M, x), info)
        print("(2) limit %d: %d windows, outcomes %s" % (limit, tot, res), flush=True)


if __name__ == "__main__":
    main(float(sys.argv[1]), int(sys.argv[2]))
