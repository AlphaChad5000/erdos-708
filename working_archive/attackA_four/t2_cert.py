"""t2_cert.py -- the order certificates CERT(order) of Proposition F2' (four/NOTES.md), recomputed with m2lib for
threshold instances (weight families as in four/gen4.py) and for arbitrary graphs.  For each instance: sources,
CERT for the orders S (size), SD (decreasing size), HS (H by size then the rest by size), W (decreasing weight,
ties by size), Wd (decreasing weight, ties by decreasing size).  Prints, per family and order, the number of
instances where CERT < sources and the largest shortfall sources - CERT, and lists the worst instances.
Usage: python t2_cert.py seed ntrials PMAX EMAX [mode]   mode = thr (default) | arb"""
import sys, random, time
from m2lib import *


def family(p, rng):
    small = primes_upto(p - 1)
    m = len(small)
    kind = rng.choice(["inc", "inc", "dec", "rand", "step", "vee", "eq"])
    a = rng.uniform(0.05, 0.6)
    b = rng.uniform(a, 1.0)
    if kind == "inc":
        z = {r: a + (b - a) * i / max(1, m - 1) for i, r in enumerate(small)}
    elif kind == "dec":
        z = {r: b - (b - a) * i / max(1, m - 1) for i, r in enumerate(small)}
    elif kind == "rand":
        z = {r: rng.uniform(0, 1) for r in small}
    elif kind == "step":
        y = rng.choice(small)
        z = {r: (a if r < y else b) for r in small}
    elif kind == "eq":
        z = {r: a for r in small}
    else:
        mid = rng.randrange(m)
        z = {r: a + (b - a) * abs(i - mid) / max(1, m - 1) for i, r in enumerate(small)}
    th = rng.choice([rng.uniform(0, 1), 2 * a - 1e-9, a + b - 1e-9, 2 * b - 1e-9, a - 1e-9])
    th = min(max(th, 0.0), 0.999)
    return kind, z, th


def main():
    seed, NT, PMAX, EMAX = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    mode = sys.argv[5] if len(sys.argv) > 5 else "thr"
    rng = random.Random(seed)
    PR = [q for q in primes_upto(PMAX) if q >= 7]
    stat = {}
    worst = []
    n = 0
    t0 = time.time()
    for _ in range(NT):
        p = rng.choice(PR)
        if mode == "thr":
            kind, z, th = family(p, rng)
            cfg = threshold_config(p, z, th)
        else:
            kind, z = "arb", None
            cfg = random_config(p, rng)
        if not cfg.V:
            continue
        L = min(int(p ** rng.uniform(1.0, EMAX)), 60000)
        memc, srcc = cfg.counts_initial(L)
        src = int(srcc[L])
        allow = int(memc[L]) - src          # A = #([1,L] cap U) - sources
        if src == 0:
            continue
        n += 1
        od = orders_for(cfg, z)
        res = {nm: cert_order(cfg, o, L) for nm, o in od.items()}
        for nm, c in res.items():
            S = stat.setdefault((kind, nm), [0, 0, 0, 0.0])
            S[0] += 1
            if c < src:
                S[1] += 1
                S[2] = max(S[2], src - c)
            # LOSS = sum_g min(z0, |Q|+Lambda) = #([1,L] cap U) - CERT ; LOSS/A = (memc - c)/allow
            S[3] = max(S[3], (int(memc[L]) - c) / max(1, allow))
        best = max(res.values())
        S = stat.setdefault((kind, "best"), [0, 0, 0, 0.0])
        S[0] += 1
        if best < src:
            S[1] += 1
            S[2] = max(S[2], src - best)
        S[3] = max(S[3], (int(memc[L]) - best) / max(1, allow))
        worst.append((src - res.get("S", 0), kind, p, L, round(th, 4) if z else None, src, res, repr(cfg)[:200]))
    print("instances with sources: %d   (time %.0fs)" % (n, time.time() - t0))
    names = ["S", "SD", "HS", "W", "Wd", "best"]
    for kind in sorted({k for (k, _) in stat}):
        row = []
        for nm in names:
            if (kind, nm) in stat:
                S = stat[(kind, nm)]
                row.append("%s: %d fail, max short %d, max LOSS/A %.2f" % (nm, S[1], S[2], S[3]))
        print("  %-5s n=%4d | %s" % (kind, stat[(kind, "S")][0], " | ".join(row)))
    worst.sort(reverse=True, key=lambda w: w[0])
    print("largest S-shortfalls:")
    for w in worst[:15]:
        print("   ", w)


if __name__ == "__main__":
    main()
