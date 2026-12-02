"""t5b_exact.py -- exact decision of (EX1**) for windows with c_q = 0 (l < p q), using check_exact of t5_ex2.py,
on the same windows as t5_ex2.py (same seeds), plus the cross-check that exact and heuristic agree when the
heuristic succeeds.  Usage: python t5b_exact.py seed ntrials PMAX LMAX [workers]"""
import sys, random, math, time
from multiprocessing import Pool
from m2lib import primes_upto
from t4_ex1 import rough_counts, hostile_x
import t5_ex2 as T


def one(args):
    seed, PMAX, LMAX = args
    rng = random.Random(seed)
    PR = [r for r in primes_upto(PMAX) if r >= 7]
    p = rng.choice(PR)
    l = int(math.exp(rng.uniform(math.log(p), math.log(LMAX))))
    Phi = rough_counts(p, l)
    P = primes_upto(p - 1)
    lcm = 1
    for r in P:
        lcm *= r ** (int(math.log(l, r)) + 1)
    xs = [("x0", 0), ("xm1", lcm - 1), ("rand", rng.randrange(10 ** 12))]
    for k in range(2):
        x, dd = hostile_x(p, l, rng)
        xs.append(("host", x))
    for mu in (0.1, 0.3):
        x, dd = hostile_x(p, l, rng, mu=mu)
        xs.append(("cover%.1f" % mu, x))
    out = []
    for kind, x in xs:
        ex = T.check_exact(p, l, x, Phi)
        he = T.check(p, l, x, Phi)
        if ex is None and not he["ok"]:
            he = dict(T.check_qfirst(p, l, x, Phi), via="qfirst")
        out.append((p, l, kind, ex, he))
    return out


def main():
    seed, NT, PMAX, LMAX = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    W = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    t0 = time.time()
    allr = []
    with Pool(W) as pool:
        for o in pool.imap_unordered(one, [(seed * 100000 + k, PMAX, LMAX) for k in range(NT)]):
            allr.extend(o)
    dec = [a for a in allr if a[3] is not None]
    print("windows %d, decided exactly (c_q = 0) %d, time %.0fs" % (len(allr), len(dec), time.time() - t0))
    bad = [a for a in dec if not a[3]["ok"]]
    print("exact failures of (EX1**):", len(bad))
    for a in bad[:20]:
        print("   ", a)
    dis = [a for a in dec if a[3]["ok"] and not a[4]["ok"]]
    print("exact ok but heuristic failed:", len(dis))
    for a in dis[:5]:
        print("   ", a)
    inc = [a for a in allr if a[3] is None and not a[4]["ok"]]
    print("c_q > 0 and neither the heuristic nor the q-first test succeeded:", len(inc))
    for a in inc[:10]:
        print("   ", a)
    print("windows needing licences (exact):", sum(1 for a in dec if a[3].get("displaced", 0) > 0))


if __name__ == "__main__":
    main()
