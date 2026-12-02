"""gen4.py -- the Theorem D certificate for (H4) with an ARBITRARY order of the primes.
For any total order on the relevant primes: sort the prime factors (below p, relevant) of c by the order; the core
of c is the shortest initial product that already has weight pattern 'heavy prime' or 'two primes with total
weight > theta'; c = core * j with j free of the primes before the last prime of the core.  The pieces are disjoint
sets of hosts, every source lies in one, and Theorem D bounds each piece from below.  So for EVERY order
CERT(order) is a valid lower bound for the number of hosts in any window, and (H4) holds if some order has
CERT(order) >= sources.  Relevant primes: heavy, or light with at least one partner (isolated primes are dropped).
Orders tried:  W  = decreasing weight (ties: size);   S  = increasing size;   SD = decreasing size;
               HS = heavy primes first (by size), then light by increasing size.
Usage: python gen4.py seed ntrials PMAX EMAX"""
import sys, random
from slack4 import SieveU
from weak import primes_upto
sys.setrecursionlimit(100000)
def cert(order, z, th, L):
    k_of = {}; sieves = {}
    def lower(l, k):
        if l <= 0: return 0
        if k not in sieves: sieves[k] = SieveU(sorted(order[:k]))
        s = sieves[k]; return max(0, s.z0(l, k) - k - s.lam(l, k))
    tot = 0
    stack = [(1, -1.0, 0)]                           # (product of an independent light prefix, its largest weight, first allowed index)
    while stack:
        g, mw, k0 = stack.pop()
        for k in range(k0, len(order)):
            y = order[k]; g2 = g * y
            if g2 > L: continue
            if z[y] > th or (mw >= 0 and z[y] + mw > th): tot += lower(L // g2, k)
            else: stack.append((g2, max(mw, z[y]), k))
    return tot
def sources(p, z, th, L, small):
    n = 0
    for u in range(p, L + 1):
        m = u; w = 0.0; om = 0
        for r in small:
            while m % r == 0: m //= r; w += z[r]; om += 1
            if om > 2: break
        if m > 1 and om <= 2 and w > th: n += 1
    return n
def orders_for(z, th, small):
    hv = [r for r in small if z[r] > th]; lt = [r for r in small if 0 < z[r] <= th]
    mx = max([z[r] for r in lt], default=0.0)
    lt = [r for r in lt if z[r] + mx > th and (z[r] + mx > th if z[r] != mx or sum(1 for q in lt if z[q] == mx) > 1 or 2 * z[r] > th else
                                                 z[r] + max([z[q] for q in lt if q != r], default=-9) > th)]
    rel = hv + lt
    return {"W": sorted(rel, key=lambda r: (-z[r], r)), "S": sorted(rel), "SD": sorted(rel, reverse=True),
            "HS": sorted(hv) + sorted(lt)}
if __name__ == "__main__":
    rnd = random.Random(int(sys.argv[1])); NT = int(sys.argv[2]); PMAX = int(sys.argv[3]); EMAX = float(sys.argv[4])
    PR = [q for q in primes_upto(PMAX) if q >= 7]
    stat = {}; allfail = []; n = 0
    for _ in range(NT):
        p = rnd.choice(PR); small = primes_upto(p - 1); m = len(small)
        kind = rnd.choice(["inc", "inc", "dec", "rand", "step", "vee"])
        a = rnd.uniform(0.05, 0.6); b = rnd.uniform(a, 1.0)
        if kind == "inc": z = {r: a + (b - a) * i / max(1, m - 1) for i, r in enumerate(small)}
        elif kind == "dec": z = {r: b - (b - a) * i / max(1, m - 1) for i, r in enumerate(small)}
        elif kind == "rand": z = {r: rnd.uniform(0, 1) for r in small}
        elif kind == "step": y = rnd.choice(small); z = {r: (a if r < y else b) + 1e-6 * i for i, r in enumerate(small)}
        else: mid = rnd.randrange(m); z = {r: a + (b - a) * abs(i - mid) / max(1, m - 1) for i, r in enumerate(small)}
        th = rnd.choice([rnd.uniform(0, 1), min(0.999, 2 * a - 1e-9), min(0.999, a + b - 1e-9), min(0.999, 2 * b - 1e-9)])
        if th < 0: continue
        L = min(int(p ** rnd.uniform(1.0, EMAX)), 200000)
        src = sources(p, z, th, L, small)
        if src == 0: continue
        n += 1
        od = orders_for(z, th, small)
        res = {nm: cert(o, z, th, L) for nm, o in od.items()}
        for nm in res:
            S = stat.setdefault((kind, nm), [0, 0]); S[0] += 1; S[1] += res[nm] < src
        S = stat.setdefault((kind, "best"), [0, 0]); S[0] += 1; S[1] += max(res.values()) < src
        if max(res.values()) < src: allfail.append((kind, p, L, round(th, 4), round(a, 3), round(b, 3), src, res))
    print("%d cases with sources" % n)
    for kind in ["inc", "dec", "rand", "step", "vee"]:
        row = ["%s fails %d" % (nm, stat.get((kind, nm), [0, 0])[1]) for nm in ["W", "S", "SD", "HS", "best"]]
        print("  %-5s cases %4d : %s" % (kind, stat.get((kind, "W"), [0, 0])[0], " | ".join(row)))
    print("cases where every order fails: %d" % len(allfail))
    for x in allfail[:12]: print("   ", x)
