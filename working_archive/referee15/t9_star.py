# Referee 15, test 9: EVIDENCE ABOUT AN UNCLAIMED STATEMENT.  Inequality (star) of Proposition F2.
#   (star)  sum_n min( z0(l_n;Q_n), |Q_n| + Lambda(l_n;Q_n) )  <=  #{k<=L : k in union C_n, k p-smooth or Omega_<p(k) >= 3}
# Part 1: an explicit counterexample, recomputed three independent ways (memoised recursion for Lambda from
#         common.py, literal membership tests, and with a strict weight vector that forces the order).
# Part 2: where (star) fails, by the order used:  equal light weights (all pairs are cores), three orders;
#         0/1 weights (heavy primes only), three orders; random strict weights (order forced).
import sys, time, random
from fractions import Fraction as Fr
import numpy as np
from multiprocessing import Pool
from common import primes_upto, z0, Lam, factor
import t5_F2 as T5


def star_literal(p, z, theta, order_key, L):
    """literal evaluation of both sides of (star) for one L, straight from the definitions.
    z: dict prime -> number, theta number, order_key: dict prime -> sort key used to break ties."""
    below = primes_upto(p - 1)
    W = [r for r in below if z[r] > 0]
    W.sort(key=lambda r: (-z[r], order_key[r]))
    pos = {r: i for i, r in enumerate(W)}
    for i in range(len(W) - 1):
        assert z[W[i]] >= z[W[i + 1]]
    cores = []
    for r in W:
        if z[r] > theta:
            cores.append((r, tuple(W[:pos[r]])))
    light = [r for r in W if not z[r] > theta]
    for i, r in enumerate(light):
        for r2 in light[i:]:
            if z[r] + z[r2] > theta:
                cores.append((r * r2, tuple(W[:pos[r2]])))
    lhs = 0
    N = 0
    detail = []
    for n, Q in cores:
        l = L // n
        if l == 0:
            continue
        a = z0(l, Q)
        b = len(Q) + Lam(l, Q)
        lhs += min(a, b)
        N += a
        detail.append((n, l, a, b))
    # right side: literal membership
    rhs = 0
    union = 0
    sources = 0
    for k in range(1, L + 1):
        hits = [n for n, Q in cores if k % n == 0 and all((k // n) % s for s in Q)]
        assert len(hits) <= 1
        f = factor(k)
        wk = sum(z[r] for r in f if r < p)
        om = sum(1 for r in f if r < p)
        rough = any(r >= p for r in f)
        if hits:
            union += 1
            assert wk > theta
            if (not rough) or om >= 3:
                rhs += 1
        if rough and om <= 2 and wk > theta:
            sources += 1
            assert hits
    assert union == N and sources == N - rhs
    return lhs, rhs, N, sources, detail


def part1():
    print("Part 1: explicit counterexample to (star)")
    p = 29
    below = primes_upto(28)
    z = {r: Fr(7, 12) for r in below}
    theta = Fr(7, 12)
    for name, key in (("ties by increasing prime", {r: r for r in below}), ("ties by decreasing prime", {r: -r for r in below})):
        for L in (116, 123, 124, 125):
            lhs, rhs, N, src, det = star_literal(p, z, theta, key, L)
            print("  p=29, all z=7/12, theta=7/12, %s, L=%d: lhs=%d rhs=%d  (N=%d, sources=%d, F2 bound N-lhs=%d)  %s"
                  % (name, L, lhs, rhs, N, src, N - lhs, "(star) FAILS" if lhs > rhs else "ok"))
    # strict weights, order forced: larger primes heavier, all light, every pair a core
    z2 = {r: Fr(50 + i, 100) for i, r in enumerate(below)}      # 0.50 .. 0.58
    theta2 = Fr(9, 10)
    key0 = {r: 0 for r in below}
    for L in (116, 124):
        lhs, rhs, N, src, det = star_literal(p, z2, theta2, key0, L)
        print("  p=29, z_r = 0.50,0.51,..,0.58 (increasing with r; order forced), theta=0.9, L=%d: lhs=%d rhs=%d (N=%d, sources=%d) %s"
              % (L, lhs, rhs, N, src, "(star) FAILS" if lhs > rhs else "ok"))
    lhs, rhs, N, src, det = star_literal(p, z, theta, {r: -r for r in below}, 124)
    print("  terms (n, l_n, z0, |Q|+Lambda) at L=124, decreasing order:", det)


def profile(args):
    """(star) for every L<=Lmax; returns (#failing L, first failing L, min slack, at L, min ratio)"""
    p, zl, theta, tiemode, Lmax, seed, label = args
    rng = random.Random(seed)
    below = primes_upto(p - 1)
    z = dict(zip(below, zl))
    if tiemode == 0:
        tiekey = {r: r for r in below}
    elif tiemode == 1:
        tiekey = {r: -r for r in below}
    else:
        tiekey = {r: rng.random() for r in below}
    W, cores = T5.make_cores(below, z, theta, tiekey)
    if not cores:
        return (label, p, tiemode, theta, 0, None, None, None)
    X = Lmax
    ar = T5.Arith(p, X)
    w = np.zeros(X + 1, dtype=np.int64)
    for q in below:
        w += z[q] * ar.V[q]
    Larr = np.arange(Lmax + 1, dtype=np.int64)
    minsum = np.zeros(Lmax + 1, dtype=np.int64)
    inU = np.zeros(X + 1, dtype=bool)
    tables = {}
    for (n, Q, e) in cores:
        key = tuple(sorted(Q))
        if key not in tables:
            tables[key] = T5.lam_z0_tables(key, Lmax // 2)
        Zt, Lt = tables[key]
        idx = Larr // n
        minsum += np.minimum(Zt[idx], len(Q) + Lt[idx])
        m = np.ones(X + 1, dtype=bool)
        m[0] = False
        for r, er in e.items():
            m &= ar.V[r] >= er
        for s in Q:
            m &= (ar.V[s] - e.get(s, 0)) == 0
        inU |= m
    notsrc = inU & (~ar.rough_part_gt1 | (ar.om >= 3))
    cumN = np.cumsum(notsrc.astype(np.int64))
    slack = cumN[1:] - minsum[1:]
    nfail = int((slack < 0).sum())
    first = int(np.argmax(slack < 0)) + 1 if nfail else None
    last = int(len(slack) - np.argmax((slack < 0)[::-1])) if nfail else None
    return (label, p, tiemode, theta, nfail, first, (int(slack.min()), int(np.argmin(slack)) + 1), last)


def part2(nproc):
    rng = random.Random(909)
    jobs = []
    U = 1000
    plist = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 127, 151, 199]
    for p in plist:
        nb = len(primes_upto(p - 1))
        Lmax = 40000
        for tm in (0, 1, 2):
            # A: equal light weights, every pair (and square) a core
            jobs.append((p, tuple([600] * nb), 600, tm, Lmax, rng.randrange(10 ** 9), "A equal light"))
            # B: 0/1 weights, all primes heavy
            jobs.append((p, tuple([U] * nb), 0, tm, Lmax, rng.randrange(10 ** 9), "B all heavy"))
            # C: half heavy (small primes), half light pairs
            jobs.append((p, tuple([U if i < nb // 2 else 400 for i in range(nb)]), 700, tm, Lmax, rng.randrange(10 ** 9), "C small heavy, large light"))
            jobs.append((p, tuple([400 if i < nb // 2 else U for i in range(nb)]), 700, tm, Lmax, rng.randrange(10 ** 9), "D large heavy, small light"))
        # E: strict weights (order forced)
        for rep in range(6):
            zl = rng.sample(range(1, U + 1), nb) if nb <= U else None
            th = rng.choice([200, 400, 500, 600, 800, 950])
            jobs.append((p, tuple(zl), th, 0, Lmax, rng.randrange(10 ** 9), "E random strict"))
        # F: strict, increasing with the prime, all light, all pairs cores (forces the decreasing order)
        jobs.append((p, tuple([500 + i for i in range(nb)]), 900, 0, Lmax, rng.randrange(10 ** 9), "F strict increasing light"))
        # G: strict, decreasing with the prime (forces the increasing order)
        jobs.append((p, tuple([600 - i for i in range(nb)]), 900, 0, Lmax, rng.randrange(10 ** 9), "G strict decreasing light"))
    print("Part 2: instances:", len(jobs), " every L <= 40000", flush=True)
    rows = []
    with Pool(nproc) as pool:
        for r in pool.imap_unordered(profile, jobs, chunksize=2):
            rows.append(r)
    names = {0: "increasing prime", 1: "decreasing prime", 2: "random"}
    summary = {}
    for (label, p, tm, theta, nfail, first, mins, last) in rows:
        key = (label, names[tm] if not label.startswith(("E", "F", "G")) else "forced")
        d = summary.setdefault(key, dict(n=0, nfailinst=0, ps=[], worst=None))
        d["n"] += 1
        if nfail:
            d["nfailinst"] += 1
            d["ps"].append((p, first, last, nfail, mins))
    for key in sorted(summary):
        d = summary[key]
        print("  %-28s order %-17s instances %3d  with a failing L: %3d" % (key[0], key[1], d["n"], d["nfailinst"]))
        for row in sorted(d["ps"])[:30]:
            print("       p=%d: first failing L=%s, last failing L<=40000: %s, number of failing L=%d, (min slack, at L)=%s" % row)


if __name__ == "__main__":
    t0 = time.time()
    part1()
    part2(int(sys.argv[1]) if len(sys.argv) > 1 else 6)
    print("time %.1fs" % (time.time() - t0))
