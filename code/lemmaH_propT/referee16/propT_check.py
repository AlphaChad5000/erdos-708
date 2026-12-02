"""Proposition T: the inequality (*), the Case A and Case B inequalities prime by prime, and the
identity [C2], for real windows I = {x+1..x+M} with fractional weights.

For a weight z (dense array indexed by prime value, z = 0 off the support) and every window start
x in [0, X) and every M in a list:
  (*)      LHS(M) = sum_{k<=M, Omega(k)=3} (w(k)-2)^+  <=  RHS(x,M) = sum_{b in I} (w(b)-1)^+
  bound    (w(k)-2)^+ <= ell(z_r1, z_r2)  for every Omega=3 k
  Case A   A_p(M) = sum_{k = p^2 r3 <= M, r3 >= p} ell(z_p,z_p) <= T(p,2)(x,M)
  Case B   B_p(M) = sum_{k = r1 p r3 <= M, r1 < p <= r3} ell(z_r1,z_p) <= T(p,1)(x,M)
  where T(p,j)(x,M) = sum_{c in I/p^j} ell(w_{<p}(c) + (j-1) z_p, z_p)   ([C2] inner sum)
  [C2]     sum_{p,j} T(p,j)(x,M) == RHS(x,M)   (checked on a sample of windows)
The maximal source set (all Omega=3 numbers <= M) is used: any S allowed in Prop T is a subset.
Weights are rounded to multiples of 2^-20, so all sums are exact in float64 and comparisons are exact.
usage: python propT_check.py N X NWEIGHTS SEED [X0]   (window starts x in [X0, X0+X))
"""
import sys, time
import numpy as np
from propT_lib import Entries, ell
from common16 import primes_upto

N = int(sys.argv[1])
X = int(sys.argv[2])
NW = int(sys.argv[3])
SEED = int(sys.argv[4])
X0 = int(sys.argv[5]) if len(sys.argv) > 5 else 0
LOG = open(f"propT_check_{N}_{X}_{NW}_{SEED}_{X0}.log", "w")


def log(*a):
    s = " ".join(str(v) for v in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


t0 = time.time()
E = Entries(N)
log(f"entries built: {E.n.size} entries for n <= {N} ({time.time() - t0:.1f}s)")
perm = np.lexsort((E.n, E.e, E.q))
qs_sorted = E.q[perm]
es_sorted = E.e[perm]
key = qs_sorted * 64 + es_sorted
bounds = np.flatnonzero(np.diff(key)) + 1
bstart = np.concatenate(([0], bounds))
bend = np.concatenate((bounds, [key.size]))
block = {(int(qs_sorted[s]), int(es_sorted[s])): (int(s), int(t)) for s, t in zip(bstart, bend)}
primes = primes_upto(N)
rng = np.random.default_rng(SEED)

Mlist = sorted(set(list(range(8, 201)) + [250, 300, 400, 500, 700, 1000, 1500, 2000, 3000, 5000]))
Mlist = [M for M in Mlist if X0 + M + X <= N]


def make_weight(kind):
    z = np.zeros(N + 1)
    if kind == "uniform":
        Z = int(rng.choice([7, 13, 30, 60, 200, 1000, N]))
        for q in primes:
            if q > Z:
                break
            z[q] = rng.random()
    elif kind == "grid":
        Z = int(rng.choice([7, 13, 30, 60, 200, 1000]))
        g = np.array([0, 1 / 6, 1 / 3, 1 / 2, 2 / 3, 5 / 6, 1])
        for q in primes:
            if q > Z:
                break
            z[q] = rng.choice(g)
    elif kind == "zero_one":
        Z = int(rng.choice([7, 13, 30, 60, 200, 1000]))
        pr = rng.random()
        for q in primes:
            if q > Z:
                break
            z[q] = 1.0 if rng.random() < pr else 0.0
    elif kind == "const":
        t = float(rng.choice([0.5, 0.55, 0.6, 2 / 3, 0.7, 0.75, 0.8, 0.9, 1.0]))
        Z = int(rng.choice([30, 200, N]))
        for q in primes:
            if q > Z:
                break
            z[q] = t
    elif kind == "step":
        y = int(rng.choice([3, 5, 7, 11, 13, 20, 30]))
        Z = int(rng.choice([50, 100, 300, 1000]))
        t = rng.random()
        for q in primes:
            if q > Z:
                break
            z[q] = 1.0 if q < y else t
    elif kind == "near_half":
        # weights near 1/2 and near 1: pairs sum just above 1, triples just above 2
        Z = int(rng.choice([30, 100, 300, 1000]))
        for q in primes:
            if q > Z:
                break
            z[q] = rng.choice([0.5 + 0.02 * rng.random(), 1.0, 0.7 + 0.01 * rng.random(), 0.0])
    elif kind == "band":
        lo = int(rng.choice([1, 2, 3, 5, 10, 20]))
        hi = lo * int(rng.choice([2, 3, 5, 10, 30]))
        t = rng.choice([1.0, rng.random()])
        for q in primes:
            if q > hi:
                break
            if q > lo:
                z[q] = t
        z[2] = rng.choice([0.0, 1.0, z[2]])
    # dyadic weights: every sum below is then exact in float64, and comparisons are exact
    return np.round(z * 2 ** 20) / 2 ** 20


kinds = ["uniform", "grid", "zero_one", "const", "step", "near_half", "band"]
res = dict(weights=0, windows=0, star_fail=0, bound_fail=0, A_fail=0, B_fail=0, c2_fail=0,
           c2_checked=0, star_min_slack=1e18, star_max_ratio=0.0, A_max_ratio=0.0, B_max_ratio=0.0,
           AB_checks=0)
worst = {}
xs = np.arange(X0, X0 + X)
for it in range(NW):
    kind = kinds[it % len(kinds)]
    z = make_weight(kind)
    res["weights"] += 1
    w = E.w_all(z)
    h = np.maximum(w - 1.0, 0.0)
    h[0] = 0.0
    Hc = np.cumsum(h)
    # global [C2] terms
    zq = z[E.q]
    cs = np.cumsum(zq)
    excl = cs - zq
    sigma = excl - excl[E.start[E.n]]
    term = ell(sigma, zq)
    term_sorted = term[perm]
    # cumulative arrays t_{p,j}
    Mmax = max(Mlist)
    cum = {}
    for p in primes:
        if p > Mmax + X:
            break
        for j in (1, 2):
            if (p, j) in block:
                s, t = block[(p, j)]
                cum[(p, j)] = np.concatenate(([0.0], np.cumsum(term_sorted[s:t])))
    for M in Mlist:
        excess, ltsum, Ap, Bp, nA, det = E.lhs_parts(M, z)
        r1, r2, r3, z1, z2, z3, wk, lt = det
        if np.any(np.maximum(wk - 2.0, 0.0) > lt):
            res["bound_fail"] += 1
        rhs = Hc[xs + M] - Hc[xs]
        res["windows"] += X
        sl = rhs.min() - excess
        if sl < 0:
            res["star_fail"] += 1
            log("STAR FAIL", kind, M, sl)
        if sl < res["star_min_slack"]:
            res["star_min_slack"] = sl
        if excess > 1e-12:
            r = excess / rhs.min() if rhs.min() > 0 else np.inf
            if r > res["star_max_ratio"]:
                res["star_max_ratio"] = r
                worst["star"] = (kind, M, int(xs[np.argmin(rhs)]), excess, rhs.min())
        # Case A and Case B for each p <= M with sources
        ps = np.nonzero((Ap > 0) | (Bp > 0))[0]
        for p in ps:
            p = int(p)
            for j, need in ((1, Bp[p]), (2, Ap[p])):
                if need <= 0:
                    continue
                pj = p ** j
                c = cum[(p, j)]
                lo = (xs + pj) // pj  # first c with p^j c >= x+1
                hi = (xs + M) // pj
                T = c[hi] - c[lo - 1]
                res["AB_checks"] += X
                tm = T.min()
                if tm < need:
                    res["B_fail" if j == 1 else "A_fail"] += 1
                    log("CASE FAIL", "B" if j == 1 else "A", kind, M, p, tm, need)
                r = need / tm if tm > 0 else np.inf
                k = "B_max_ratio" if j == 1 else "A_max_ratio"
                if r > res[k]:
                    res[k] = r
                    worst[k] = (kind, M, p, int(xs[np.argmin(T)]), need, tm)
    # [C2] identity on a sample of windows
    for _ in range(5):
        M = int(rng.choice(Mlist))
        x = int(rng.integers(X0, X0 + X))
        qq, ee, tm_, sg, direct = E.c2_terms(x, M, z)
        res["c2_checked"] += 1
        if tm_.sum() != direct:
            res["c2_fail"] += 1
            log("C2 FAIL", x, M, tm_.sum(), direct)
    if it % 20 == 0:
        log(f"[{it}] {time.time() - t0:.0f}s", {k: res[k] for k in ('star_fail', 'A_fail', 'B_fail', 'c2_fail')},
            f"star ratio {res['star_max_ratio']:.4f} A {res['A_max_ratio']:.4f} B {res['B_max_ratio']:.4f}")
log("result:", res)
log("worst:", worst)
log(f"time {time.time() - t0:.1f}s")
LOG.close()
