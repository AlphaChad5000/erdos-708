"""The matrix statement (DS2) for Erdos #708.

Window I = {x+1..x+M}.  Find U >= 0 on pairs (k, b), k in [2, M], b in I, such
that for every prime power q <= M
    every row k = 0 (mod q):     sum over columns b = 0 (mod q) of U[k,b] >= 1,
    every column b = 0 (mod q):  sum over rows    k = 0 (mod q) of U[k,b] <= 1,
and all row sums are <= t.   t*(M, x) = least such t.

If t* <= 2 for every window then tau*(S) <= 2|S| for every S in [1, M], which is
the threshold-2 hinge inequality, and with Theorem R gives g(n) <= (2+o(1)) n.
"""
import sys, math, random, time
from lib708 import *


def prime_powers_upto(M):
    out = []
    for p in primes_upto(M):
        q = p
        while q <= M:
            out.append(q)
            q *= p
    return sorted(out)


def solve_ds2(M, x, rows=None, objective="maxrow", verbose=False):
    """rows: iterable of k (default 2..M).  Returns (value, status)."""
    if rows is None:
        rows = range(2, M + 1)
    rows = sorted(rows)
    I0 = x + 1
    qs = prime_powers_upto(M)
    # variables: pairs (k, b) with gcd > 1
    var = {}
    ks, bs = [], []
    for k in rows:
        fk = [p for p, e in factor(k)]
        seen = set()
        for p in fk:
            first = ((I0 + p - 1) // p) * p
            for b in range(first, x + M + 1, p):
                if b not in seen:
                    seen.add(b)
                    var[(k, b)] = len(ks)
                    ks.append(k); bs.append(b)
    nv = len(ks)
    tvar = nv if objective == "maxrow" else None
    ntot = nv + (1 if objective == "maxrow" else 0)
    R, C, V, ub = [], [], [], []
    r = 0
    ks_a = np.array(ks); bs_a = np.array(bs)
    rowset = set(rows)
    for q in qs:
        idx = np.nonzero((ks_a % q == 0) & (np.array([b % q == 0 for b in bs])))[0]
        if len(idx) == 0:
            continue
        # row constraints: -sum <= -1
        byk = {}
        byb = {}
        for i in idx:
            byk.setdefault(ks[i], []).append(i)
            byb.setdefault(bs[i], []).append(i)
        for k in rows:
            if k % q == 0:
                lst = byk.get(k, [])
                for i in lst:
                    R.append(r); C.append(i); V.append(-1.0)
                ub.append(-1.0); r += 1
        for b, lst in byb.items():
            for i in lst:
                R.append(r); C.append(i); V.append(1.0)
            ub.append(1.0); r += 1
    if objective == "maxrow":
        byk = {}
        for i, k in enumerate(ks):
            byk.setdefault(k, []).append(i)
        for k, lst in byk.items():
            for i in lst:
                R.append(r); C.append(i); V.append(1.0)
            R.append(r); C.append(tvar); V.append(-1.0)
            ub.append(0.0); r += 1
        c = np.zeros(ntot); c[tvar] = 1.0
    else:
        c = np.ones(ntot)
    A = csr_matrix((V, (R, C)), shape=(r, ntot))
    res = linprog(c, A_ub=A, b_ub=np.array(ub), bounds=[(0, None)] * ntot, method="highs")
    if res.status != 0:
        return None, res.status, None
    return res.fun, 0, (res.x, ks, bs)


def centre_shift_exact(M, pos, extra=0):
    """x with x+pos divisible by p^(floor(log_p M)+extra) exactly, for all p <= M."""
    conds = []
    for p in primes_upto(M):
        q = p
        while q * p <= M:
            q *= p
        q *= p ** extra
        conds.append(((q - pos) % (q * p), q * p))  # x+pos = q (mod q p): exact valuation
    x, m = crt_shift(conds)
    return x


if __name__ == "__main__":
    from split_assign import tight_shift
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
    Ms = [int(v) for v in sys.argv[2].split(",")] if len(sys.argv) > 2 else [20, 40, 60, 90]
    for M in Ms:
        out = []
        t0 = time.time()
        for name, x in [("aligned", 0),
                        ("tight1", tight_shift(M, rng)), ("tight2", tight_shift(M, rng)),
                        ("random", random_shift(M, rng)),
                        ("centre-mid", centre_shift_exact(M, (M + 1) // 2)),
                        ("centre-1/3", centre_shift_exact(M, M // 3)),
                        ("centre-end", centre_shift_exact(M, M)),
                        ("centre-1", centre_shift_exact(M, 1))]:
            v, st, _ = solve_ds2(M, x)
            out.append(f"{name}={'INFEASIBLE' if v is None else f'{v:.4f}'}")
        print(f"M={M:4d}  t*: " + "  ".join(out) + f"   ({time.time()-t0:.0f}s)")
        sys.stdout.flush()
