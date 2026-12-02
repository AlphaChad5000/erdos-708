# Referee 15, test 5: Proposition F2 (a),(b),(c),(d) on instances with weights in multiples of 1/12,
# with direct counts on windows; and -- labelled separately, as evidence about UNCLAIMED statements --
# (H4) and (star) on the same instances.
#
# Instance: prime p, weights z_r in {0..12}/12 for the primes r<p, theta in {0..11}/12, an order on W
# (decreasing weight, ties broken by increasing prime / decreasing prime / at random).
# Since all weights are multiples of 1/12, theta in {0,1/12,...,11/12} represents every theta in [0,1).
#
# Windows: every J = {x+1..x+L} inside [1, X].  When X >= (period of the indicator) + L this is every
# window position; the script says for which instances that is the case.
import sys, time, random, itertools
import numpy as np
from multiprocessing import Pool
from common import primes_upto, z0, Lam

UNIT = 12


def lam_z0_tables(Q, mmax):
    """independent array implementation: returns (Z, LM) with Z[m] = z0(m;Q), LM[m] = Lambda(m;Q), m=0..mmax."""
    Q = sorted(Q)
    k = len(Q)
    midx = np.arange(mmax + 1, dtype=np.int64)
    free = np.ones(mmax + 1, dtype=np.int64)
    free[0] = 0
    Zs = []
    Ls = []
    lam = np.zeros(mmax + 1, dtype=np.int64)
    for i in range(k + 1):
        # prefix Q[:i]
        Zs.append(np.cumsum(free))
        if i >= 2:
            b = i - 1            # new larger prime Q[b]; pairs (Q[a], Q[b]) with a<b
            for a in range(1, b):   # a = 0 contributes 0
                d = Q[a] * Q[b]
                if d > mmax:
                    break
                idx = midx // d
                lam = lam + np.minimum(Zs[a][idx], a + Ls[a][idx])
        Ls.append(lam.copy())
        if i < k and Q[i] <= mmax:
            free[Q[i]::Q[i]] = 0
    return Zs[k], Ls[k]


class Arith:
    """valuations of the primes below p for the integers 1..X"""
    def __init__(self, p, X):
        self.p = p
        self.X = X
        self.below = [q for q in primes_upto(p - 1)]
        self.V = {}
        smooth = np.ones(X + 1, dtype=np.int64)
        om = np.zeros(X + 1, dtype=np.int64)
        for q in self.below:
            v = np.zeros(X + 1, dtype=np.int64)
            pe = q
            while pe <= X:
                v[pe::pe] += 1
                smooth[pe::pe] *= q
                pe *= q
            v[0] = 0
            self.V[q] = v
            om += v
        smooth[0] = 0
        self.smooth = smooth
        self.om = om                                   # Omega_<p
        self.rough_part_gt1 = smooth < np.arange(X + 1)  # has a prime factor >= p
        self.rough_part_gt1[0] = False


def make_cores(below, z, theta, tiekey):
    W = [r for r in below if z[r] > 0]
    W.sort(key=lambda r: (-z[r], tiekey[r]))
    pos = {r: i for i, r in enumerate(W)}
    cores = []   # (n, Q tuple (set), exponents dict)
    for r in W:
        if z[r] > theta:
            cores.append((r, tuple(W[:pos[r]]), {r: 1}))
    light = [r for r in W if z[r] <= theta]
    for i, r in enumerate(light):
        for r2 in light[i:]:
            if z[r] + z[r2] > theta:
                e = {r: 2} if r == r2 else {r: 1, r2: 1}
                cores.append((r * r2, tuple(W[:pos[r2]]), e))
    return W, cores


def sliding_min(cum, L, X):
    # cum[t] = #{c<=t}; windows {x+1..x+L}, x = 0..X-L
    return int((cum[L:X + 1] - cum[0:X + 1 - L]).min())


def run_instance(args):
    (p, zlist, tiemode, X, Lstar, Lwin_all, Lwin_extra, seed, exhaustive_flag) = args
    rng = random.Random(seed)
    ar = Arith(p, X)
    below = ar.below
    z = dict(zip(below, zlist))
    if tiemode == 0:
        tiekey = {r: r for r in below}
    elif tiemode == 1:
        tiekey = {r: -r for r in below}
    else:
        tiekey = {r: rng.random() for r in below}
    w = np.zeros(X + 1, dtype=np.int64)
    for q in below:
        w += z[q] * ar.V[q]
    res = dict(args=(p, tuple(zlist), tiemode), n_theta=0, bad=[], star_fail=[], h4_fail=[],
               c_checks=0, c_tight=None, c_eq=0, u_checks=0, u_tight=None, u_eq=0,
               star_checks=0, star_tight=None, star_eq=0, h4_checks=0, h4_tight=None, h4_eq=0,
               h4_exhaustive=0, c_exhaustive=0)
    Ls_win = list(range(1, Lwin_all + 1)) + [L for L in Lwin_extra if L <= X // 2]
    tables = {}
    for theta in range(0, UNIT):
        W, cores = make_cores(below, z, theta, tiekey)
        if not cores:
            continue
        res["n_theta"] += 1
        # periods
        perC = 1
        for r in W:
            perC *= r * r
        perH = 1
        for r in W:
            e = theta // z[r] + 1            # least e with e*z_r > theta
            perH *= r ** e
        cnt = np.zeros(X + 1, dtype=np.int16)
        memb = []
        for (n, Q, e) in cores:
            m = np.ones(X + 1, dtype=bool)
            m[0] = False
            for r, er in e.items():
                m &= ar.V[r] >= er
            for s in Q:
                m &= (ar.V[s] - e.get(s, 0)) == 0
            # literal cross-check of the definition on a short range
            for c in range(1, min(X, 400) + 1):
                lit = (c % n == 0) and all((c // n) % s for s in Q)
                if lit != bool(m[c]):
                    res["bad"].append(("membership", theta, n, c))
                    break
            memb.append(m)
            cnt += m
        # (a)
        if int(cnt.max()) > 1:
            res["bad"].append(("(a) not disjoint", theta))
        if np.any((cnt == 1) & ~(w > theta)):
            res["bad"].append(("(a) weight", theta))
        inU = cnt >= 1
        # (b)
        counted = ar.rough_part_gt1 & (ar.om <= 2) & (w > theta)        # right side of (H4)
        if np.any(counted & ~inU):
            res["bad"].append(("(b) coverage", theta, int(np.argmax(counted & ~inU))))
        notsrc = inU & (~ar.rough_part_gt1 | (ar.om >= 3))
        # the k in the union not counted on the right of (H4) must be exactly `notsrc`
        if np.any((inU & ~counted) != notsrc):
            res["bad"].append(("(d) description of the uncounted k", theta))
        cumU = np.cumsum(inU.astype(np.int64))
        cumS = np.cumsum(counted.astype(np.int64))
        cumN = np.cumsum(notsrc.astype(np.int64))
        cumT = np.cumsum((w > theta).astype(np.int64))
        # tables
        Lmax = Lstar
        Larr = np.arange(Lmax + 1, dtype=np.int64)
        Nsum = np.zeros(Lmax + 1, dtype=np.int64)
        minsum = np.zeros(Lmax + 1, dtype=np.int64)
        boundsum = np.zeros(Lmax + 1, dtype=np.int64)
        per_core = []
        for (n, Q, e), m in zip(cores, memb):
            key = tuple(sorted(Q))
            if key not in tables:
                tables[key] = lam_z0_tables(key, Lmax // 2)
            Zt, Lt = tables[key]
            idx = Larr // n
            z0n = Zt[idx]
            lamn = Lt[idx]
            cum = np.cumsum(m.astype(np.int64))
            # (c) first part, every L <= Lmax
            if not np.array_equal(cum[:Lmax + 1], z0n):
                res["bad"].append(("(c) count in [1,L]", theta, n))
            bnd = np.maximum(0, z0n - len(Q) - lamn)
            Nsum += z0n
            minsum += np.minimum(z0n, len(Q) + lamn)
            boundsum += bnd
            need = any(int(bnd[L]) > 0 for L in Ls_win if L <= Lmax)
            per_core.append((n, Q, cum if need else None, bnd))
            # spot cross-check of the two implementations of z0 and Lambda
            for L in (Lmax, Lmax // 3, rng.randint(1, Lmax)):
                if z0(L // n, Q) != int(z0n[L]) or Lam(L // n, Q) != int(lamn[L]):
                    res["bad"].append(("table mismatch", theta, n, L))
        # (d) identities for every L <= Lmax
        if not np.array_equal(Nsum, cumU[:Lmax + 1]):
            res["bad"].append(("(d) N = #union in [1,L]", theta))
        if not np.array_equal(cumS[:Lmax + 1], Nsum - cumN[:Lmax + 1]):
            res["bad"].append(("(d) rhs(H4) = N - uncounted", theta))
        if not np.array_equal(boundsum, Nsum - minsum):
            res["bad"].append(("(d) bound = N - sum min", theta))
        # (star) as written vs "bound >= number of sources", every L in 1..Lmax
        star = minsum[1:] <= cumN[1:Lmax + 1]
        alt = boundsum[1:] >= cumS[1:Lmax + 1]
        if not np.array_equal(star, alt):
            res["bad"].append(("(d) equivalence", theta))
        res["star_checks"] += Lmax
        slack = cumN[1:Lmax + 1] - minsum[1:]
        if not star.all():
            Lbad = int(np.argmin(star)) + 1
            res["star_fail"].append((theta, Lbad, int(minsum[Lbad]), int(cumN[Lbad]), int((~star).sum()), int(slack.min()), int(np.argmin(slack)) + 1))
        nz = minsum[1:] > 0
        if nz.any():
            res["star_eq"] += int((slack[nz] == 0).sum())
            rel = (cumN[1:Lmax + 1][nz] / minsum[1:][nz])
            j = int(np.argmin(rel))
            Lj = int(np.nonzero(nz)[0][j]) + 1
            cand = (float(rel[j]), theta, Lj, int(minsum[Lj]), int(cumN[Lj]))
            if res["star_tight"] is None or cand[0] < res["star_tight"][0]:
                res["star_tight"] = cand
        # windows
        exC = X >= perC + max(Ls_win)
        exH = X >= perH + max(Ls_win)
        if exC:
            res["c_exhaustive"] += 1
        if exH:
            res["h4_exhaustive"] += 1
        for L in Ls_win:
            if L > Lmax:
                continue
            # (c) second part, per core (only where the bound is positive)
            for (n, Q, cum, bnd) in per_core:
                b = int(bnd[L])
                if b > 0:
                    mw = sliding_min(cum, L, X)
                    res["c_checks"] += 1
                    if mw < b:
                        res["bad"].append(("(c) window bound", theta, n, L, mw, b))
                    if mw == b:
                        res["c_eq"] += 1
                    if res["c_tight"] is None or mw - b < res["c_tight"][0]:
                        res["c_tight"] = (mw - b, theta, n, L)
            # union
            bU = int(boundsum[L])
            mwU = sliding_min(cumU, L, X)
            res["u_checks"] += 1
            if mwU < bU:
                res["bad"].append(("(d) union window bound", theta, L, mwU, bU))
            if bU > 0 and mwU == bU:
                res["u_eq"] += 1
            if bU > 0 and (res["u_tight"] is None or mwU - bU < res["u_tight"][0]):
                res["u_tight"] = (mwU - bU, theta, L, mwU, bU)
            # (H4) itself [UNCLAIMED]
            mwT = sliding_min(cumT, L, X)
            if mwT < mwU:
                res["bad"].append(("lhs(H4) < #union", theta, L))
            s = int(cumS[L])
            res["h4_checks"] += 1
            if mwT < s:
                res["h4_fail"].append((theta, L, mwT, s))
            if s > 0:
                if mwT == s:
                    res["h4_eq"] += 1
                if res["h4_tight"] is None or mwT - s < res["h4_tight"][0]:
                    res["h4_tight"] = (mwT - s, theta, L, mwT, s)
    return res


def main():
    t0 = time.time()
    mode = sys.argv[1] if len(sys.argv) > 1 else "A"
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 18
    rng = random.Random(55)
    jobs = []
    if mode == "A":
        # small p: p=5 all weight vectors, p=7 all, p=11 random; every window position for the C_n (period prod r^2)
        for zl in itertools.product(range(13), repeat=2):
            for tm in (0, 1):
                jobs.append((5, zl, tm, 4000, 1500, 150, [200, 300, 500, 720, 1000], rng.randrange(10 ** 9), True))
        for zl in itertools.product(range(13), repeat=3):
            for tm in (0, 1):
                jobs.append((7, zl, tm, 10000, 3000, 80, [150, 200, 300, 450, 900, 1000], rng.randrange(10 ** 9), True))
        for _ in range(500):
            zl = tuple(rng.choice([0, 3, 4, 5, 6, 7, 8, 12, rng.randint(0, 12)]) for _ in range(4))
            jobs.append((11, zl, rng.choice([0, 1, 2]), 120000, 5000, 100, [128, 150, 210, 300, 420, 500, 1000], rng.randrange(10 ** 9), True))
    else:
        for p in (13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 97):
            nb = len(primes_upto(p - 1))
            fams = []
            fams.append([7] * nb); fams.append([6] * nb); fams.append([12] * nb); fams.append([4] * nb); fams.append([5] * nb)
            fams.append([1] * nb); fams.append([3] * nb)
            fams.append([12 if i < nb // 2 else 7 for i in range(nb)])
            fams.append([7 if i < nb // 2 else 12 for i in range(nb)])
            fams.append([12 if i < 3 else 6 for i in range(nb)])
            fams.append([0 if i < 2 else 7 for i in range(nb)])
            fams.append([0 if i < 3 else 6 for i in range(nb)])
            fams.append([0 if i < 3 else 12 for i in range(nb)])
            fams.append([8 if i % 2 else 4 for i in range(nb)])
            fams.append([max(1, 12 - i) for i in range(nb)])
            fams.append([min(12, 1 + i) for i in range(nb)])
            for _ in range(10):
                fams.append([rng.randint(0, 12) for _ in range(nb)])
            for _ in range(6):
                fams.append([rng.choice([0, 6, 7, 12]) for _ in range(nb)])
            for _ in range(6):
                fams.append([rng.choice([0, 0, 4, 5, 7]) for _ in range(nb)])
            for _ in range(4):
                fams.append([rng.choice([5, 6, 7]) for _ in range(nb)])
            for zl in fams:
                for tm in (0, 1, 2):
                    jobs.append((p, tuple(zl), tm, 60000, 20000, 60, [80, 100, 128, 150, 200, 256, 300, 400, 500, 700, 1000, 1500, 2000, 3000, 5000],
                                 rng.randrange(10 ** 9), False))
    print("mode", mode, "instances (p, z, order):", len(jobs), flush=True)
    agg = dict(n_theta=0, bad=0, star_fail=0, h4_fail=0, c_checks=0, c_eq=0, u_checks=0, u_eq=0, star_checks=0, star_eq=0,
               h4_checks=0, h4_eq=0, h4_exhaustive=0, c_exhaustive=0)
    tight = dict(c_tight=None, u_tight=None, star_tight=None, h4_tight=None)
    star_fail_examples = []
    h4_fail_examples = []
    n_inst_star_fail = 0
    with Pool(nproc) as pool:
        for i, r in enumerate(pool.imap_unordered(run_instance, jobs, chunksize=2)):
            for k in ("n_theta", "c_checks", "c_eq", "u_checks", "u_eq", "star_checks", "star_eq", "h4_checks", "h4_eq", "h4_exhaustive", "c_exhaustive"):
                agg[k] += r[k]
            agg["bad"] += len(r["bad"])
            if r["bad"] and agg["bad"] <= 30:
                print("BAD (claimed statement fails):", r["args"], r["bad"][:5], flush=True)
            if r["star_fail"]:
                n_inst_star_fail += 1
                agg["star_fail"] += sum(f[4] for f in r["star_fail"])
                if len(star_fail_examples) < 40:
                    star_fail_examples.append((r["args"], r["star_fail"][:3]))
            if r["h4_fail"]:
                agg["h4_fail"] += len(r["h4_fail"])
                if len(h4_fail_examples) < 40:
                    h4_fail_examples.append((r["args"], r["h4_fail"][:3]))
            for k in tight:
                if r[k] is not None and (tight[k] is None or r[k][0] < tight[k][0]):
                    tight[k] = r[k] + (r["args"],)
            if (i + 1) % 200 == 0:
                print("  ...", i + 1, "instances, %.0fs" % (time.time() - t0), flush=True)
    print("instances x theta with at least one core:", agg["n_theta"])
    print("CLAIMED (a),(b),(c),(d): failures:", agg["bad"])
    print("  (c) per-core window bound: checks (core, L) with positive bound:", agg["c_checks"], " equality:", agg["c_eq"], " tightest (slack, theta, n, L, inst):", tight["c_tight"])
    print("  (d) union window bound: checks:", agg["u_checks"], " equality (bound>0):", agg["u_eq"], " tightest (slack, theta, L, minwin, bound, inst):", tight["u_tight"])
    print("  theta-instances in which the windows tested cover every position: for the C_n:", agg["c_exhaustive"], " for (H4):", agg["h4_exhaustive"])
    print("UNCLAIMED (star): pairs (instance-theta, L) tested:", agg["star_checks"], " failures:", agg["star_fail"], " instances with a failure:", n_inst_star_fail,
          " equality cases:", agg["star_eq"], " smallest ratio rhs/lhs (ratio, theta, L, lhs, rhs, inst):", tight["star_tight"])
    for ex in star_fail_examples[:40]:
        print("   (star) fails: inst (p, z*12, tie)=%s : (theta*12, first L, lhs, rhs, #L failing, min slack, at L) %s" % ex)
    print("UNCLAIMED (H4): (instance-theta, L) window minima tested:", agg["h4_checks"], " failures:", agg["h4_fail"], " equality cases (rhs>0):", agg["h4_eq"],
          " tightest (slack, theta, L, minwin, rhs, inst):", tight["h4_tight"])
    for ex in h4_fail_examples:
        print("   (H4) fails:", ex)
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
