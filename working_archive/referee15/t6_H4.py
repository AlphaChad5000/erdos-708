# Referee 15, test 6: EVIDENCE ABOUT AN UNCLAIMED STATEMENT.  Statement (H4) by adversarial search.
#   (H4): #{c in J : w_<p(c) > theta} >= #{u<=L : u has a prime factor >= p, Omega_<p(u) <= 2, w_<p(u) > theta}
# The window is described by one offset t_q per prime q<p: v_q(c_i) = v_q(t_q + i), i = 1..L  (every choice of
# offsets is realised by a real window, by the Chinese remainder theorem; see pattern() in t3_propT.py).
# A coordinate search over the offsets (all residues of one prime at a time, random tie-breaking, sideways
# moves allowed, several restarts including the initial segment) minimises the left side.
# Weights are multiples of 1/12, theta in {0..11}/12.
import sys, time, random
import numpy as np
from multiprocessing import Pool
from common import primes_upto
import t3_propT as T3

UNIT = 12


def rhs_counts(p, below, z, Lmax):
    """returns array R[theta][L] for theta=0..11, L=0..Lmax"""
    w = np.zeros(Lmax + 1, dtype=np.int64)
    om = np.zeros(Lmax + 1, dtype=np.int64)
    smooth = np.ones(Lmax + 1, dtype=np.int64)
    for q in below:
        pe = q
        while pe <= Lmax:
            w[pe::pe] += z[q]
            om[pe::pe] += 1
            smooth[pe::pe] *= q
            pe *= q
    rough = smooth < np.arange(Lmax + 1)
    rough[0] = False
    R = []
    for theta in range(UNIT):
        ind = rough & (om <= 2) & (w > theta)
        R.append(np.cumsum(ind.astype(np.int64)))
    return R


def pattern_capped(q, L, cap):
    """valuation pattern of the prime q for windows of length L, when valuations above `cap` make no difference
    (cap = least e with e*z_q > theta).  Returns (pat, modulus); v_q(c_i) := pat[t+i], t in [0, modulus).
    * q(q-1) >= L: fewer than q multiples of q in a window, all can have valuation exactly 1: modulus q.
    * else, with q^E > L minimal: if cap < E the truncated valuation min(v_q, cap) is periodic mod q^cap (exact);
      otherwise the pattern v_q(j), j <= q^E + L, modulus q^E (as in t3_propT.pattern)."""
    if q * (q - 1) >= L:
        pat = np.zeros(q + L + 1, dtype=np.int64)
        pat[q::q] = 1
        return pat, q
    E = 1
    while q ** E <= L:
        E += 1
    if cap < E:
        mod = q ** cap
        n = mod + L + 1
        pat = np.zeros(n, dtype=np.int64)
        pe = q
        for e in range(1, cap + 1):
            pat[pe::pe] += 1
            pe *= q
        pat[0] = cap          # j = 0 stands for a multiple of q^cap
        return pat, mod
    return T3.pattern(q, L)


def min_window(below, z, theta, L, pats, rng, restarts=3, sweeps=4, target=None):
    """adversarial minimum of #{i<=L : sum_q z_q v_q(t_q+i) > theta}"""
    act = [k for k, q in enumerate(below) if z[q] > 0]
    best_overall = None
    for rep in range(restarts):
        if rep == 0:
            offs = {k: 0 for k in act}
        else:
            offs = {k: rng.randrange(pats[k][1]) for k in act}
        V = {k: pats[k][0][offs[k] + 1:offs[k] + 1 + L] for k in act}
        w = np.zeros(L, dtype=np.int64)
        for k in act:
            w = w + z[below[k]] * V[k]
        best = int((w > theta).sum())
        for sw in range(sweeps):
            order = act[:]
            rng.shuffle(order)
            changed = False
            for k in order:
                zk = z[below[k]]
                pat, mod = pats[k]
                base = w - zk * V[k]
                win = np.lib.stride_tricks.sliding_window_view(pat[1:], L)[:mod]
                step = max(1, 3_000_000 // L)
                vals = np.empty(mod, dtype=np.int64)
                for s0 in range(0, mod, step):
                    vals[s0:s0 + step] = ((base[None, :] + zk * win[s0:s0 + step]) > theta).sum(axis=1)
                mn = int(vals.min())
                if mn <= best:
                    cands = np.nonzero(vals == mn)[0]
                    t = int(cands[rng.randrange(len(cands))])
                    if mn < best:
                        changed = True
                    best = mn
                    offs[k] = t
                    V[k] = pat[t + 1:t + 1 + L]
                    w = base + zk * V[k]
            if not changed and sw >= 1:
                break
        if best_overall is None or best < best_overall:
            best_overall = best
        if target is not None and best_overall < target:
            break
    return best_overall


def run(args):
    p, zl, Ls, seed = args
    rng = random.Random(seed)
    below = primes_upto(p - 1)
    z = dict(zip(below, zl))
    Lmax = max(Ls)
    R = rhs_counts(p, below, z, Lmax)
    out = dict(args=(p, tuple(zl)), n=0, fail=[], tight=None, eq=0, skipped=0)
    for L in Ls:
        for theta in range(UNIT):
            r = int(R[theta][L])
            if r == 0:
                continue
            pats = [pattern_capped(q, L, theta // z[q] + 1) if z[q] > 0 else None for q in below]
            work = sum(pt[1] for pt in pats if pt is not None) * L
            if work > 2.5e8:
                out["skipped"] += 1
                continue
            mw = min_window(below, z, theta, L, pats, rng, target=r)
            out["n"] += 1
            if mw < r:
                out["fail"].append((theta, L, mw, r))
            if mw == r:
                out["eq"] += 1
            if out["tight"] is None or mw / r < out["tight"][0]:
                out["tight"] = (mw / r, theta, L, mw, r)
    return out


def main():
    t0 = time.time()
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 18
    scale = sys.argv[2] if len(sys.argv) > 2 else "full"
    rng = random.Random(606)
    jobs = []
    plist = [7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 61, 71, 97]
    if scale == "quick":
        plist = [7, 13, 19, 29]
    for p in plist:
        nb = len(primes_upto(p - 1))
        fams = []
        fams.append([7] * nb); fams.append([6] * nb); fams.append([12] * nb); fams.append([4] * nb); fams.append([1] * nb)
        fams.append([12 if i < nb // 2 else 7 for i in range(nb)])
        fams.append([7 if i < nb // 2 else 12 for i in range(nb)])
        fams.append([0 if i < 2 else 7 for i in range(nb)])
        fams.append([0 if i < 3 else 6 for i in range(nb)])
        fams.append([0 if i < 3 else 12 for i in range(nb)])
        fams.append([8 if i % 2 else 4 for i in range(nb)])
        fams.append([max(1, 12 - i) for i in range(nb)])
        for _ in range(3):
            fams.append([rng.randint(0, 12) for _ in range(nb)])
        for _ in range(2):
            fams.append([rng.choice([0, 6, 7, 12]) for _ in range(nb)])
        for _ in range(2):
            fams.append([rng.choice([0, 0, 4, 5, 7]) for _ in range(nb)])
        for zl in fams:
            Ls = sorted(set([2 * p, 2 * p + 1, 3 * p, 4 * p + 1, 5 * p, 6 * p, 7 * p + 3, 10 * p, p * p - 1, p * p, p * p + p,
                             rng.randint(2 * p, 12 * p), rng.randint(2 * p, 30 * p), rng.randint(p, 3 * p * p)]))
            Ls = [L for L in Ls if L <= 1600]
            jobs.append((p, tuple(zl), Ls, rng.randrange(10 ** 9)))
    print("instances (p, z):", len(jobs), flush=True)
    n = 0; nfail = 0; eq = 0; tight = None; skipped = 0
    fails = []
    with Pool(nproc) as pool:
        for i, o in enumerate(pool.imap_unordered(run, sorted(jobs, key=lambda j: -j[0]), chunksize=1)):
            n += o["n"]; eq += o["eq"]; skipped += o["skipped"]
            if o["fail"]:
                nfail += len(o["fail"])
                fails.append((o["args"], o["fail"][:5]))
                print("(H4) FAILS [unclaimed]:", o["args"], o["fail"][:5], flush=True)
            if o["tight"] is not None and (tight is None or o["tight"][0] < tight[0]):
                tight = o["tight"] + (o["args"],)
            if (i + 1) % 50 == 0:
                print("  ...", i + 1, "instances, %.0fs" % (time.time() - t0), flush=True)
    print("UNCLAIMED (H4), adversarial search: (p, z, theta, L) cases with rhs>0:", n, " failures:", nfail, " equality:", eq, " skipped as too large:", skipped)
    print("  tightest (minwin / rhs, theta*12, L, minwin, rhs, (p, z*12)):", tight)
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
