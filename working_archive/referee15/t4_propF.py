# Referee 15, test 4: Proposition F.
# Part 1 (bookkeeping, exact rationals).  For a with Omega(a) in {3,4}, prime factors r1<=...<=rO, x_i = z_{r_i},
#   sigma_i = x_1+...+x_i:
#     (w(a)-2)^+ <= (sigma_{O-1}-1)^+ = sum_{i=2}^{O-1} l(sigma_{i-1}, x_i)
#     for 2<=i<=O-1, p=r_i, r_i the j-th copy of p:  term_i = l(w_<p(u)+(j-1)z_p, z_p), u=a/p^j,
#     Omega_<p(u) = i-j <= 2, u has exactly O-i >= 1 prime factors >= p, j<=3, pair (p,j) used once by a.
#   Done for every a <= 30000 with Omega in {3,4} (several weightings) and for random large a with forced
#   repetition patterns (p^3 r, r^2 p q, p^4, ...).
# Part 2 (windows, exact integers in units 1/D).  S = all a<=M with Omega(a) in {3,4}.
#   per pair (p,j): inner sum over I/p^j  >=  sum of the terms of the sources at (p,j)
#       j=3 and j=2: claimed unconditionally (the latter by Lemma H)
#       j=1: is (H4) integrated over theta -> CONDITIONAL; reported separately as evidence
#   and (*) for this S (conditional on (H4)); reported separately as evidence.
import sys, time, random
from fractions import Fraction as Fr
import numpy as np
from multiprocessing import Pool
from common import primes_upto, factor, ell
import t3_propT as T3

D = T3.D


def part1_one(a, z):
    """z: dict prime -> Fraction (missing = 0). returns list of problems (empty if fine)."""
    f = factor(a)
    O = len(f)
    assert O in (3, 4)
    x = [z.get(r, Fr(0)) for r in f]
    sig = [Fr(0)]
    for xi in x:
        sig.append(sig[-1] + xi)
    w = sig[O]
    prob = []
    lhs = max(w - 2, 0)
    mid = max(sig[O - 1] - 1, 0)
    terms = [ell(sig[i - 1], x[i - 1]) for i in range(2, O)]
    if not (lhs <= mid):
        prob.append("first inequality")
    if mid != sum(terms):
        prob.append("telescoping")
    used = set()
    for i in range(2, O):
        p = f[i - 1]
        j = sum(1 for t in range(i) if f[t] == p)       # r_i is the j-th copy of p
        u = a // p ** j
        if a % p ** j:
            prob.append("p^j does not divide a")
        fu = factor(u)
        w_lt = sum((z.get(r, Fr(0)) for r in fu if r < p), Fr(0))
        om_lt = sum(1 for r in fu if r < p)
        n_ge = sum(1 for r in fu if r >= p)
        if terms[i - 2] != ell(w_lt + (j - 1) * z.get(p, Fr(0)), z.get(p, Fr(0))):
            prob.append("term identity i=%d" % i)
        if om_lt != i - j or om_lt > 2:
            prob.append("Omega_<p(u) != i-j at i=%d" % i)
        if n_ge != O - i or n_ge < 1:
            prob.append("u has %d factors >= p, expected %d" % (n_ge, O - i))
        if j > 3:
            prob.append("j>3")
        if (p, j) in used:
            prob.append("pair used twice")
        used.add((p, j))
    return prob


def part1():
    rng = random.Random(4)
    nbad = 0
    ncheck = 0
    pr = primes_upto(30000)
    # exhaustive a <= 30000
    weightings = []
    for t in range(6):
        if t == 0:
            z = {q: Fr(1) for q in pr}
        elif t == 1:
            z = {q: Fr(rng.randint(0, 12), 12) for q in pr}
        elif t == 2:
            z = {q: Fr(rng.choice([0, 1])) for q in pr}
        elif t == 3:
            z = {q: Fr(7, 12) for q in pr}
        elif t == 4:
            z = {q: Fr(rng.randint(0, 1000), 1000) for q in pr}
        else:
            z = {q: Fr(rng.choice([0, 6, 12]), 12) for q in pr}
        weightings.append(z)
    patterns_seen = {}
    for a in range(8, 30001):
        f = factor(a)
        if len(f) in (3, 4):
            pat = tuple(f.count(r) for r in sorted(set(f)))
            patterns_seen[pat] = patterns_seen.get(pat, 0) + 1
            for z in weightings:
                pb = part1_one(a, z)
                ncheck += 1
                if pb:
                    nbad += 1
                    if nbad < 10:
                        print("PART1 BAD", a, f, pb)
    # random large a with every repetition pattern
    small = primes_upto(200)
    pats = [(1, 1, 1), (2, 1), (1, 2), (3,), (1, 1, 1, 1), (2, 1, 1), (1, 2, 1), (1, 1, 2), (2, 2), (3, 1), (1, 3), (4,)]
    for _ in range(40000):
        pat = rng.choice(pats)
        ps = sorted(rng.sample(small, len(pat)))
        a = 1
        for q, e in zip(ps, pat):
            a *= q ** e
        mode = rng.randint(0, 3)
        if mode == 0:
            z = {q: Fr(rng.randint(0, 12), 12) for q in ps}
        elif mode == 1:
            z = {q: Fr(rng.choice([0, 1])) for q in ps}
        elif mode == 2:
            z = {q: Fr(rng.randint(0, 10 ** 6), 10 ** 6) for q in ps}
        else:
            z = {q: Fr(rng.choice([0, 1, 5, 6, 7, 11, 12]), 12) for q in ps}
        pb = part1_one(a, z)
        ncheck += 1
        if pb:
            nbad += 1
            if nbad < 10:
                print("PART1 BAD", a, ps, pat, pb)
    print("Part 1: checks:", ncheck, " failures:", nbad, " exponent patterns seen for a<=30000:", patterns_seen, flush=True)


class Sources4:
    def __init__(self, M, primes):
        self.M = M
        self.primes = primes
        n = len(primes)
        idx = {q: k for k, q in enumerate(primes)}
        self.all = []           # prime index lists for a with Omega in {3,4}, padded with n (weight 0)
        groups = {}             # (k,j) -> list of (i0,i1) indices of primes below p in u (padded with n)
        for a in range(8, M + 1):
            f = factor(a)
            O = len(f)
            if O in (3, 4):
                ks = [idx[r] for r in f]
                self.all.append(ks + [n] * (4 - O))
                for i in range(2, O):
                    p = f[i - 1]
                    j = sum(1 for t in range(i) if f[t] == p)
                    u = a // p ** j
                    below = [idx[r] for r in factor(u) if r < p]     # independent of the claim Omega_<p(u)=i-j
                    assert len(below) <= 2
                    below = below + [n] * (2 - len(below))
                    groups.setdefault((idx[p], j), []).append(below)
        self.all = np.array(self.all, dtype=np.int64).reshape(-1, 4)
        self.groups = {key: np.array(v, dtype=np.int64).reshape(-1, 2) for key, v in groups.items()}


def evaluate4(src, z, V):
    primes = src.primes
    n = len(primes)
    z = np.asarray(z, dtype=np.int64)
    zz = np.concatenate([z, [0]])
    w = z @ V
    rhs = int(np.maximum(w - D, 0).sum())
    wa = zz[src.all].sum(axis=1) if len(src.all) else np.zeros(0, dtype=np.int64)
    lhs = int(np.maximum(wa - 2 * D, 0).sum())
    wlt = np.zeros(V.shape[1], dtype=np.int64)
    res = dict(lhs=lhs, rhs=rhs, fail={1: 0, 2: 0, 3: 0}, tight={1: None, 2: None, 3: None}, termsum=0)
    for k in range(n):
        zk = int(z[k])
        for j in (1, 2, 3):
            if (k, j) not in src.groups:
                continue
            g = src.groups[(k, j)]
            terms = int(T3.ellv(zz[g[:, 0]] + zz[g[:, 1]] + (j - 1) * zk, zk).sum())
            res["termsum"] += terms
            sel = V[k] >= j
            inner = int(T3.ellv(wlt[sel] + (j - 1) * zk, zk).sum())
            if terms > inner:
                res["fail"][j] += 1
            if terms > 0:
                rel = inner / terms
                if res["tight"][j] is None or rel < res["tight"][j][0]:
                    res["tight"][j] = (rel, inner - terms, primes[k], terms, inner)
        wlt = wlt + zk * V[k]
    return res


def run_M(args):
    M, seed = args
    rng = random.Random(seed)
    primes = primes_upto(M)
    src = Sources4(M, primes)
    pats = [T3.pattern(q, M) for q in primes]
    N = 1
    for q in primes:
        e = 1
        while q ** e <= M * M:
            e += 1
        N *= q ** e
    st = dict(M=M, n=0, viol_star=0, viol_terms=0, fail={1: 0, 2: 0, 3: 0}, tight={1: None, 2: None, 3: None}, min_ratio=None)

    def record(name, z, V, tag):
        r = evaluate4(src, z, V)
        st["n"] += 1
        if r["lhs"] > r["termsum"]:
            st["viol_terms"] += 1
        if r["lhs"] > r["rhs"]:
            st["viol_star"] += 1
            print("(*) for Omega<=4 FAILS (unclaimed/conditional):", M, name, tag, r, flush=True)
        for j in (1, 2, 3):
            st["fail"][j] += r["fail"][j]
            if r["fail"][j]:
                print("pair (p,%d) inequality FAILS:" % j, M, name, tag, r, flush=True)
            if r["tight"][j] is not None and (st["tight"][j] is None or r["tight"][j][0] < st["tight"][j][0]):
                st["tight"][j] = r["tight"][j] + (M, name, tag)
        if r["lhs"] > 0:
            ratio = r["rhs"] / r["lhs"]
            if st["min_ratio"] is None or ratio < st["min_ratio"][0]:
                st["min_ratio"] = (ratio, r["lhs"], r["rhs"], M, name, tag)

    for name, z in T3.weight_families(primes, M, rng):
        z = np.array(z, dtype=np.int64)
        xs = [0, 1, M, rng.randint(0, 10 ** 6), rng.randint(0, 10 ** 12), rng.randint(0, 10 ** 30)]
        for t in (0, 1, M // 2, M // 2 + 1, M - 1, M, rng.randint(0, M)):
            xs.append(N - t)
            xs.append(3 * N - t)
        for x in xs:
            V = T3.real_window_vals(x, M, primes)
            record(name, z, V, "x=%s" % (x if x < 10 ** 15 else "big"))
        for rep in range(3):
            if rep == 0:
                offs = [0] * len(primes)
            else:
                offs = [rng.randrange(pats[k][1]) for k in range(len(primes))]
            offs, best = T3.descend(None, z, M, primes, pats, offs, sweeps=3, rng=rng)
            V = T3.virtual_vals(offs, M, primes, pats)
            record(name, z, V, "descent")
    return st


def main():
    t0 = time.time()
    part1()
    Ms = list(range(16, 81, 2)) + [84, 90, 96, 100, 105, 120, 128, 144, 150, 168, 180, 200, 210, 240, 256, 300, 360, 420, 500, 600, 750, 1000]
    jobs = [(M, 4000 + M) for M in Ms]
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 18
    tot = 0; vs = 0; vt = 0
    fail = {1: 0, 2: 0, 3: 0}; tight = {1: None, 2: None, 3: None}; mr = None
    with Pool(nproc) as pool:
        for s in pool.imap_unordered(run_M, sorted(jobs, key=lambda j: -j[0]), chunksize=1):
            tot += s["n"]; vs += s["viol_star"]; vt += s["viol_terms"]
            for j in (1, 2, 3):
                fail[j] += s["fail"][j]
                if s["tight"][j] is not None and (tight[j] is None or s["tight"][j][0] < tight[j][0]):
                    tight[j] = s["tight"][j]
            if s["min_ratio"] and (mr is None or s["min_ratio"][0] < mr[0]):
                mr = s["min_ratio"]
            print("M=%d done n=%d" % (s["M"], s["n"]), flush=True)
    print("Part 2: (weight, window) cases:", tot)
    print("  sum_a (w(a)-2)^+ > sum of terms (claimed bound) failures:", vt)
    print("  pair (p,3) failures [claimed]:", fail[3], " tightest (inner/terms, slack, p, terms, inner, M, weights, window):", tight[3])
    print("  pair (p,2) failures [claimed]:", fail[2], " tightest:", tight[2])
    print("  pair (p,1) failures [CONDITIONAL on (H4)]:", fail[1], " tightest:", tight[1])
    print("  (*) for S = {Omega<=4} failures [CONDITIONAL on (H4)]:", vs, " smallest rhs/lhs:", mr)
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
