# Referee 15, test 7: inequality (*) of Proposition T with the WORST weight found by linear programming.
# For a fixed window I and a fixed set S' of numbers a<=M with Omega(a)=3,
#    D(S') = max over weights z in [0,1]^primes of  sum_{a in S'} (w(a)-2) - sum_{b in I} (w(b)-1)^+
# is a linear programme.  (*) for all weights and all S (with Omega<=3)  <=>  D(S') <= 0 for every S'.
# Alternating ascent: S' = all a<=M with Omega=3 (or a random subset) -> LP -> z* -> S' := {a : w(a) > 2}
# -> LP -> z -> move the window (coordinate search over the residues, minimising the right side) -> repeat.
# Every LP optimum z is also rounded to integers/10^6 and (*) is re-checked in exact arithmetic for
# S = all a<=M with Omega(a)=3.
import sys, time, random
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, identity
from multiprocessing import Pool
from common import primes_upto, factor
import t3_propT as T3

SC = 10 ** 6


def solve_lp(A_S, V, lam=1.0):
    """A_S: (nS x nprimes) exponent matrix of the chosen a; V: (nprimes x M) valuations in the window.
    maximise sum_a (A_S z)_a - sum_b u_b  s.t. u_b >= (V^T z)_b - 1, u>=0, 0<=z<=1."""
    npr, M = V.shape
    c = np.concatenate([-A_S.sum(axis=0), lam * np.ones(M)])
    # V^T z - u <= 1
    A_ub = hstack([csr_matrix(V.T.astype(float)), -identity(M, format="csr")], format="csr")
    b_ub = np.ones(M)
    bounds = [(0, 1)] * npr + [(0, None)] * M
    r = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert r.status == 0, r.message
    return -r.fun, r.x[:npr]


def exact_check(Aall, V, z):
    zi = np.rint(z * SC).astype(np.int64)
    wa = Aall @ zi
    lhs = int(np.maximum(wa - 2 * SC, 0).sum())
    wb = zi @ V
    rhs = int(np.maximum(wb - SC, 0).sum())
    return lhs, rhs


def run(args):
    M, seed, nstart, nstart2 = args
    rng = random.Random(seed)
    primes = primes_upto(M)
    idx = {q: k for k, q in enumerate(primes)}
    rows = []
    for a in range(8, M + 1):
        f = factor(a)
        if len(f) == 3:
            row = np.zeros(len(primes), dtype=np.int64)
            for r in f:
                row[idx[r]] += 1
            rows.append(row)
    Aall = np.array(rows, dtype=np.int64).reshape(-1, len(primes))
    pats = [T3.pattern(q, M) for q in primes]
    out = dict(M=M, lps=0, maxD=None, max_rel=None, exact_viol=0, exact_n=0, min_exact_ratio=None, max_ratio2=None)
    if len(Aall) == 0:
        return out
    for start in range(nstart):
        if start == 0:
            offs = [0] * len(primes)
        else:
            offs = [rng.randrange(pats[k][1]) for k in range(len(primes))]
        if start % 3 == 2:
            mask = np.array([rng.random() < 0.5 for _ in range(len(Aall))])
            if not mask.any():
                mask[:] = True
        else:
            mask = np.ones(len(Aall), dtype=bool)
        for rnd in range(5):
            V = T3.virtual_vals(offs, M, primes, pats)
            val, z = solve_lp(Aall[mask], V)
            out["lps"] += 1
            Dv = val - 2 * int(mask.sum())
            cand = (Dv, M, int(mask.sum()), start, rnd)
            if out["maxD"] is None or Dv > out["maxD"][0]:
                out["maxD"] = cand
            rel = val / (2 * int(mask.sum()))          # tau(S')/(2|S'|) must be <= 1
            if out["max_rel"] is None or rel > out["max_rel"][0]:
                out["max_rel"] = (rel, M, int(mask.sum()), start, rnd)
            lhs, rhs = exact_check(Aall, V, z)
            out["exact_n"] += 1
            if lhs > rhs:
                out["exact_viol"] += 1
                print("EXACT VIOLATION of (*)", M, lhs, rhs, flush=True)
            if lhs > 0:
                ratio = rhs / lhs
                if out["min_exact_ratio"] is None or ratio < out["min_exact_ratio"][0]:
                    out["min_exact_ratio"] = (ratio, lhs, rhs, M, start, rnd)
            wa = Aall @ z
            newmask = wa > 2 + 1e-9
            if not newmask.any():
                break
            # move the window against the current weight
            zi = np.rint(z * T3.D).astype(np.int64)
            offs, _ = T3.descend(None, zi, M, primes, pats, list(offs), sweeps=2, rng=rng)
            if np.array_equal(newmask, mask) and rnd >= 2:
                mask = newmask
                continue
            mask = newmask
    # ---- phase 2: maximise the ratio  lhs/rhs = sum_a (w(a)-2)^+ / sum_b (w(b)-1)^+   (must stay <= 1)
    npr = len(primes)
    for start in range(nstart2):
        offs = [0] * npr if start % 2 == 0 else [rng.randrange(pats[k][1]) for k in range(npr)]
        kind = start % 5
        if kind == 0:
            z = np.ones(npr)
        elif kind == 1:
            z = np.array([1.0 if rng.random() < 0.6 else 0.0 for _ in range(npr)])
        elif kind == 2:
            z = np.array([1.0 if q * q <= M else 0.0 for q in primes])
        elif kind == 3:
            z = np.array([rng.uniform(0.5, 1.0) for _ in range(npr)])
        else:
            z = np.array([1.0 if rng.random() < 0.3 else 0.0 for _ in range(npr)])
        last = None
        for rnd in range(10):
            V = T3.virtual_vals(offs, M, primes, pats)
            lhs, rhs = exact_check(Aall, V, z)
            out["exact_n"] += 1
            if lhs > rhs:
                out["exact_viol"] += 1
                print("EXACT VIOLATION of (*)", M, lhs, rhs, flush=True)
            if lhs == 0:
                break
            ratio = lhs / rhs
            if out["max_ratio2"] is None or ratio > out["max_ratio2"][0]:
                out["max_ratio2"] = (ratio, lhs, rhs, M, start, rnd)
            if last is not None and ratio <= last + 1e-9 and rnd >= 4:
                break
            last = ratio
            mask = (Aall @ z) > 2 + 1e-9
            if not mask.any():
                break
            val, znew = solve_lp(Aall[mask], V, lam=ratio)
            out["lps"] += 1
            z = znew
            zi = np.rint(z * T3.D).astype(np.int64)
            offs, _ = T3.descend(None, zi, M, primes, pats, list(offs), sweeps=2, rng=rng)
    return out


def main():
    t0 = time.time()
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    Ms = list(range(8, 64)) + [64, 72, 80, 90, 96, 100, 110, 120, 128, 140, 150, 160, 180, 200, 210, 240, 256, 300]
    jobs = [(M, 7000 + M, 9 if M <= 128 else 6, 40 if M <= 128 else 20) for M in Ms]
    lps = 0; ev = 0; en = 0
    maxD = None; maxrel = None; minr = None; maxr2 = None
    with Pool(nproc) as pool:
        for o in pool.imap_unordered(run, sorted(jobs, key=lambda j: -j[0]), chunksize=1):
            lps += o["lps"]; ev += o["exact_viol"]; en += o["exact_n"]
            if o["maxD"] is not None and (maxD is None or o["maxD"][0] > maxD[0]):
                maxD = o["maxD"]
            if o["max_rel"] is not None and (maxrel is None or o["max_rel"][0] > maxrel[0]):
                maxrel = o["max_rel"]
            if o["min_exact_ratio"] is not None and (minr is None or o["min_exact_ratio"][0] < minr[0]):
                minr = o["min_exact_ratio"]
            if o["max_ratio2"] is not None and (maxr2 is None or o["max_ratio2"][0] > maxr2[0]):
                maxr2 = o["max_ratio2"]
            print("M=%d: lps=%d max_rel=%s max lhs/rhs=%s" % (o["M"], o["lps"], o["max_rel"], o["max_ratio2"]), flush=True)
    print("LPs solved:", lps)
    print("largest D(S') = tau(S') - 2|S'| (must be <= 0):", maxD)
    print("largest tau(S')/(2|S'|) (must be <= 1):", maxrel)
    print("exact re-checks of (*) at the LP optima:", en, " violations:", ev, " smallest rhs/lhs:", minr)
    print("phase 2 (ratio ascent): largest lhs/rhs of (*) found (must be <= 1): (ratio, lhs, rhs [units 1e-6], M, start, round)", maxr2)
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
