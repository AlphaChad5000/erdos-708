"""The 'all but one prime' matching graph Gamma1 for Erdos #708.

k ~ b  (k in S, b in the window I)  iff  k / gcd(k, b) is 1 or a prime,
i.e. b is a multiple of k/p for some prime p | k.

If Gamma1(S, I) has a matching saturating S' then S' has a cover of size
<= 2|S'| (host gcd(k, mu(k)) at mu(k); the single missing prime unit of k
goes to any element with a free unit of that prime, which exists by counting).
Unmatched elements cost at most Omega(k) <= log2(M) window elements each.
So  g(S, I) <= 2|S| + def(S, I) * log2(M),  def = Hall deficiency.

For a fixed window, def(S) <= def([2, M]) for every S, so def([2,M]) is the
universal number for that window.
"""
import sys, math, random, time
from lib708 import *
from scipy.sparse.csgraph import maximum_bipartite_matching


def gamma1_edges(S, x, M, skip_primes=True):
    I0 = x + 1
    rows, cols = [], []
    idx = {}
    for k in S:
        f = factor(k)
        if skip_primes and len(f) == 1 and f[0][1] == 1:
            continue
        r = idx.setdefault(k, len(idx))
        seen = set()
        for p, e in f:
            d = k // p
            first = ((I0 + d - 1) // d) * d
            for b in range(first, x + M + 1, d):
                if b not in seen:
                    seen.add(b)
                    rows.append(r); cols.append(b - I0)
    return idx, rows, cols


def deficiency(S, x, M):
    """Hall deficiency of Gamma1(S, I).  Primes are skipped: a prime is adjacent
    to every window element, so (as |S| <= M) primes can always be matched last."""
    idx, rows, cols = gamma1_edges(S, x, M)
    n = len(idx)
    if n == 0:
        return 0, 0
    G = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(n, M))
    match = maximum_bipartite_matching(G, perm_type="column")
    matched = int((match >= 0).sum())
    return n - matched, n


def build_cover(S, x, M):
    """Full construction: maximum matching in Gamma1, single missing prime units
    on free units, unmatched elements unit by unit.  Returns the cover (verified
    exactly by the caller) and the deficiency."""
    I0 = x + 1
    S = sorted(S)
    idx, rows, cols = gamma1_edges(S, x, M, skip_primes=False)
    inv = {r: k for k, r in idx.items()}
    n = len(idx)
    G = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(n, M))
    match = maximum_bipartite_matching(G, perm_type="column")
    used = {}          # (b, p) -> units consumed
    B = set()
    need = []          # (p, units) still to place
    unmatched = 0
    for r in range(n):
        k = inv[r]
        if match[r] >= 0:
            b = I0 + int(match[r])
            B.add(b)
            for p, e in factor(k):
                h = min(e, vp(b, p))
                if h:
                    used[(b, p)] = used.get((b, p), 0) + h
                if e - h:
                    need.append((p, e - h))
        else:
            unmatched += 1
            for p, e in factor(k):
                need.append((p, e))
    # place single units on free units, preferring elements already in B
    byp = {}
    for p, u in need:
        byp[p] = byp.get(p, 0) + u
    for p, u in byp.items():
        first = ((I0 + p - 1) // p) * p
        mult = list(range(first, x + M + 1, p))
        mult.sort(key=lambda b: (b not in B))
        for b in mult:
            if u == 0:
                break
            free = vp(b, p) - used.get((b, p), 0)
            if free > 0:
                t = min(free, u)
                used[(b, p)] = used.get((b, p), 0) + t
                u -= t
                B.add(b)
        assert u == 0, "not enough free units (should be impossible)"
    return sorted(B), unmatched


if __name__ == "__main__":
    from split_assign import tight_shift
    from ds2 import centre_shift_exact
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
    Ms = [int(v) for v in sys.argv[2].split(",")] if len(sys.argv) > 2 else [50, 100, 200, 400]
    for M in Ms:
        out = []
        t0 = time.time()
        S = list(range(2, M + 1))
        for name, x in [("tight", tight_shift(M, rng)), ("tight", tight_shift(M, rng)),
                        ("random", random_shift(M, rng)),
                        ("centre-mid", centre_shift_exact(M, (M + 1) // 2)),
                        ("centre-1/3", centre_shift_exact(M, M // 3)),
                        ("centre-1/5", centre_shift_exact(M, M // 5))]:
            d, n = deficiency(S, x, M)
            out.append(f"{name}:{d}")
        print(f"M={M:6d}  deficiency of Gamma1([2,M]):  " + "  ".join(out) + f"   ({time.time()-t0:.0f}s)")
        sys.stdout.flush()
