# Referee 15, test 10: Lemma H for LARGE sets H (period far too large for an exhaustive pass):
# adversarial search for a window with few multiples of primes of H.  A window is given by one residue per
# prime (x = -t_q mod q); greedy start (each prime in turn covers as few new positions as possible... i.e.
# the residue class with the fewest still-uncovered positions is the one that is HIT, to keep the union
# small we instead choose the class hitting the most ALREADY covered positions) followed by coordinate
# descent with random restarts.  Compared with
#   R_step2 = #{u<=L: H-div} - sum_a m_a   (bound proved in Steps 1-2),  R_step4, R_stated (p = next prime).
import sys, time, random
import numpy as np
from multiprocessing import Pool
from common import primes_upto, z0, Lam, next_prime, spf_sieve


def min_union(H, L, rng, restarts=4, sweeps=6):
    """heuristic minimum over windows of #{i in 1..L : some q in H divides (t_q + i)}"""
    H = list(H)
    best_all = None
    idx = np.arange(1, L + 1)
    for rep in range(restarts):
        if rep == 0:
            offs = {q: 0 for q in H}                    # the initial segment
        else:
            offs = {q: rng.randrange(q) for q in H}
        cover = np.zeros(L, dtype=np.int32)             # number of primes of H dividing position i
        for q in H:
            cover[(q - offs[q] - 1) % q::q] += 1        # positions i (0-based i-1) with (t+i) % q == 0
        best = int((cover > 0).sum())
        for sw in range(sweeps):
            order = H[:]
            rng.shuffle(order)
            changed = False
            for q in order:
                cur = (q - offs[q] - 1) % q
                cover[cur::q] -= 1
                # cost of class r = number of positions in class r that are currently uncovered
                unc = (cover == 0).astype(np.int64)
                cost = np.bincount(np.arange(L) % q, weights=unc, minlength=q)
                mn = cost.min()
                cands = np.nonzero(cost == mn)[0]
                r = int(cands[rng.randrange(len(cands))])
                cover[r::q] += 1
                offs[q] = (q - r - 1) % q
                nb = int((cover > 0).sum())
                if nb < best:
                    changed = True
                best = min(best, nb)
            if not changed and sw >= 1:
                break
        cur_val = int((cover > 0).sum())
        best = min(best, cur_val)
        if best_all is None or best < best_all:
            best_all = best
    return best_all


def run(args):
    H, Ls, seed = args
    rng = random.Random(seed)
    H = tuple(sorted(H))
    Lmax = max(Ls)
    p = next_prime(H[-1])
    spf = spf_sieve(Lmax)
    hdiv = np.zeros(Lmax + 1, dtype=np.int64)
    for h in H:
        if h <= Lmax:
            hdiv[h::h] = 1
    hdiv[0] = 0
    gpf = np.ones(Lmax + 1, dtype=np.int64)
    for u in range(2, Lmax + 1):
        q = u // int(spf[u])
        gpf[u] = max(int(spf[u]), int(gpf[q])) if q > 1 else int(spf[u])
    Harr = np.array(H)
    c_hdiv = np.cumsum(hdiv)
    c_st = np.cumsum(hdiv * (gpf >= p))
    gH = np.isin(gpf, Harr).astype(np.int64); gH[0] = 0
    c_gH = np.cumsum(gH)
    out = dict(H=(H[0], H[-1], len(H)), n=0, bad=[], tight2=None, eq2=0, tight_st=None)
    for L in Ls:
        mw = min_union(H, L, rng)
        sm = 0
        for i, a in enumerate(H):
            la = L // a
            if la >= 1:
                sm += min(z0(la, H[:i]), i + Lam(la, H[:i]))
        R2 = int(c_hdiv[L]) - sm
        R4 = int(c_hdiv[L] - c_gH[L])
        Rst = int(c_st[L])
        out["n"] += 1
        if not (mw >= R2 >= R4 >= Rst):
            out["bad"].append((L, mw, R2, R4, Rst))
        if mw == R2:
            out["eq2"] += 1
        if out["tight2"] is None or mw - R2 < out["tight2"][0]:
            out["tight2"] = (mw - R2, L, mw, R2)
        if Rst > 0 and (out["tight_st"] is None or mw / Rst < out["tight_st"][0]):
            out["tight_st"] = (mw / Rst, L, mw, Rst)
    return out


def main():
    t0 = time.time()
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    rng = random.Random(1010)
    jobs = []
    allp = primes_upto(400)
    for pmax in (47, 53, 61, 71, 83, 97, 113, 127, 151, 199, 251, 307, 397):
        seg = [q for q in allp if q <= pmax]
        Ls = sorted(set([pmax + 1, 2 * pmax, 3 * pmax + 1, 5 * pmax, 10 * pmax, 30 * pmax, 1000, 2500, 5000, 12000] +
                        [rng.randint(pmax, 20 * pmax) for _ in range(4)]))
        jobs.append((tuple(seg), Ls, rng.randrange(10 ** 9)))                       # initial segment
        for lo in (3, 5, 7, 11, 13, 23):
            jobs.append((tuple(q for q in seg if q >= lo), Ls, rng.randrange(10 ** 9)))   # without the smallest primes
        for _ in range(6):
            k = rng.randint(max(3, len(seg) // 3), len(seg))
            jobs.append((tuple(sorted(rng.sample(seg, k))), Ls, rng.randrange(10 ** 9)))  # random subsets
        jobs.append((tuple(q for q in seg if 2 * q > pmax), Ls, rng.randrange(10 ** 9)))  # band (pmax/2, pmax]
    print("sets H:", len(jobs), flush=True)
    n = 0; nbad = 0; eq2 = 0; t2 = None; tst = None
    with Pool(nproc) as pool:
        for o in pool.imap_unordered(run, jobs, chunksize=1):
            n += o["n"]; eq2 += o["eq2"]
            if o["bad"]:
                nbad += len(o["bad"])
                print("VIOLATION", o["H"], o["bad"][:4], flush=True)
            if o["tight2"] is not None and (t2 is None or o["tight2"][0] < t2[0]):
                t2 = o["tight2"] + (o["H"],)
            if o["tight_st"] is not None and (tst is None or o["tight_st"][0] < tst[0]):
                tst = o["tight_st"] + (o["H"],)
    print("pairs (H,L):", n, " violations:", nbad)
    print("smallest (found window count) - R_step2: (slack, L, window, R_step2, (min H, max H, |H|))", t2, " equality cases:", eq2)
    print("smallest (found window count) / R_stated with R_stated>0:", tst)
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
