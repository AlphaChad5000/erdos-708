"""Adversarial windows built by a greedy sieve.

For each prime p (in a chosen order and range) pick the residue class of positions that are
multiples of p so as to hit as FEW still-unsifted positions as possible.  This is the standard
greedy construction of dense admissible sets: it produces windows with as many elements as
possible free of the chosen primes, which is exactly the obstruction to the matching statement.

For each window we report
  rough   = number of window elements with no prime factor <= M/2
  pi(M)+1 = the largest value of `rough` compatible with a full matching of {2..M}
  def     = Hall deficiency of the matching graph for {2..M}
  def_half= Hall deficiency for the M/2 composites that have the fewest neighbours
"""
import sys, random, math, time
from lib708 import *
from scipy.sparse.csgraph import maximum_bipartite_matching


def greedy_window(M, plist, rng, mode="min"):
    """Return x with residues chosen greedily for primes in plist (in that order); other primes
    <= M get random residues.  mode 'min' = hit fewest survivors, 'max' = hit most hit positions
    (concentrate multiples)."""
    alive = np.ones(M + 1, dtype=bool); alive[0] = False
    hits = np.zeros(M + 1, dtype=np.int32)
    conds = []
    chosen = set(plist)
    for p in plist:
        best, bestv = None, None
        cand = list(range(p))
        rng.shuffle(cand)
        for r in cand:           # positions i = r (mod p), i in 1..M  (r = 0 means p, 2p, ..)
            idx = np.arange(r if r > 0 else p, M + 1, p)
            v = int(alive[idx].sum()) if mode == "min" else -int(hits[idx].sum())
            if bestv is None or v < bestv:
                best, bestv = r, v
        idx = np.arange(best if best > 0 else p, M + 1, p)
        alive[idx] = False
        hits[idx] += 1
        # x + i = 0 (mod p) for i = best (mod p)  ->  x = -best (mod p); give exact valuation 1 at
        # a random one of these positions' lifts by choosing x mod p^2 at random among lifts
        q = p * p
        lift = (-best) % p + p * rng.randrange(p)
        conds.append((lift % q, q))
    for p in primes_upto(M):
        if p in chosen:
            continue
        q = p * p
        conds.append((rng.randrange(q), q))
    x, m = crt_shift(conds)
    return x


def analyse(M, x):
    I0 = x + 1
    half = M // 2
    small = primes_upto(half)
    rough = 0
    for i in range(M):
        b = I0 + i
        if all(b % p for p in small):
            rough += 1
    comps = [k for k in range(2, M + 1) if not (len(factor(k)) == 1 and factor(k)[0][1] == 1)]
    rows, cols, deg = [], [], []
    for r, k in enumerate(comps):
        seen = set()
        for p, e in factor(k):
            d = k // p
            first = ((I0 + d - 1) // d) * d
            for b in range(first, x + M + 1, d):
                if b not in seen:
                    seen.add(b); rows.append(r); cols.append(b - I0)
        deg.append(len(seen))
    n = len(comps)
    G = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(n, M))
    match = maximum_bipartite_matching(G, perm_type="column")
    d_full = n - int((match >= 0).sum())
    # the M/2 composites with the fewest neighbours
    order = np.argsort(deg)[: M // 2]
    Gh = G[order]
    mh = maximum_bipartite_matching(Gh, perm_type="column")
    d_half = len(order) - int((mh >= 0).sum())
    return rough, d_full, d_half, min(deg)


if __name__ == "__main__":
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    Ms = [int(v) for v in sys.argv[2].split(",")] if len(sys.argv) > 2 else [100, 300, 1000]
    for M in Ms:
        piM = len(primes_upto(M))
        allp = primes_upto(M // 2)
        tests = [("all primes<=M/2, small first", allp, "min"),
                 ("all primes<=M/2, large first", allp[::-1], "min"),
                 ("primes<=sqrt(M)", [p for p in allp if p * p <= M], "min"),
                 ("primes in (sqrt M, M/2]", [p for p in allp if p * p > M], "min"),
                 ("concentrate, large first", allp[::-1], "max"),
                 ("concentrate, small first", allp, "max")]
        for name, pl, mode in tests:
            t0 = time.time()
            x = greedy_window(M, pl, rng, mode)
            rough, d_full, d_half, mind = analyse(M, x)
            print(f"M={M:5d} {name:30s} rough={rough:4d}  pi(M)+1={piM+1:4d}  def(all)={d_full:3d}  def(hardest half)={d_half:3d}  min degree={mind}  ({time.time()-t0:.0f}s)")
            sys.stdout.flush()
