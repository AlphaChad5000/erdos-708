"""lpworst.py -- how expensive can a set of n numbers up to M really be, as a function of the density n/M?
For a window I of length M the fractional cover number of a set S is
    tau*(S) = min sum y_b,  0 <= y_b <= 1,  sum_b v_r(b) y_b >= v_r(prod S) for every prime r,
and g(S, x) < tau*(S) + (number of primes).  For a fixed window the worst set of size n is searched by
alternating: solve the LP for S, read the prices z_r of the primes (dual solution), replace S by the n numbers
k <= M with the largest weight w(k) = sum z_r v_r(k), repeat while tau* increases.  Several starts.
Windows: 'rand' (random position), 'centre' (centred on a common multiple of everything), 'hostile' (position chosen
prime by prime so that multiples of different primes avoid each other as far as possible).
Usage: python lpworst.py M seed"""
import sys, random, numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
M = int(sys.argv[1]); rnd = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
pr = [p for p in range(2, M + 1) if all(p % d for d in range(2, int(p ** .5) + 1))]
pidx = {p: i for i, p in enumerate(pr)}
V0 = np.zeros((len(pr), M + 1))                       # valuations of 1..M
for i, p in enumerate(pr):
    q = p
    while q <= M:
        V0[i, q::q] += 1; q *= p
CEN = np.array([float(int(np.log(M) / np.log(p) + 1e-9)) for p in pr])   # centre: largest power of p up to M, no more
def window(kind):
    V = np.zeros((len(pr), M))                         # column j <-> element x + j + 1
    if kind == "centre":
        c = rnd.randrange(M // 4, 3 * M // 4)          # element at column c is the common multiple
        for j in range(M):
            d = abs(j - c)
            V[:, j] = V0[:, d] if d else CEN
        return V
    occupied = np.zeros(M)
    order = pr[::-1] if kind == "hostile" else pr
    for p in order:
        i = pidx[p]
        if kind == "rand":
            r = rnd.randrange(p ** 12)
        else:                                          # hostile: residue that hits the least occupied positions
            best = min(range(p), key=lambda s: (occupied[s::p].sum(), rnd.random())) if p <= 400 else \
                   min(rnd.sample(range(p), 40), key=lambda s: occupied[s::p].sum())
            r = best + p * rnd.randrange(p ** 6)
        q = p; k = 1
        while q <= M * 4 and k <= 12:
            V[i, (r % q)::q] += 1; q *= p; k += 1
        if kind == "hostile": occupied[(r % p)::p] += 1
    return V
def solve(V, S):
    alpha = V0[:, S].sum(axis=1)
    res = linprog(np.ones(M), A_ub=-csr_matrix(V), b_ub=-alpha, bounds=(0, 1), method="highs")
    z = -res.ineqlin.marginals
    return res.fun, z
OMEGA = V0.sum(axis=0)
def start_sets(n):
    yield "top", list(range(M - n + 1, M + 1))
    yield "random", rnd.sample(range(2, M + 1), n)
    yield "many factors", list(np.argsort(-OMEGA[2:])[:n] + 2)
    for k in (2, 3, 4):                                                    # exactly k prime factors, the largest such numbers
        c = [a for a in range(M, 1, -1) if OMEGA[a] == k]
        if len(c) >= n: yield "Omega=%d" % k, c[:n]
    r = M ** 0.5                                                           # products of two primes near sqrt(M)
    c = sorted({p * q for p in pr for q in pr if r / 3 < p <= q <= 3 * r and p * q <= M}, key=lambda a: -min(x for x in pr if a % x == 0))
    if len(c) >= n: yield "pairs", c[:n]
    r3 = M ** (1 / 3)
    ps = [p for p in pr if r3 / 2.5 < p <= 2.5 * r3]
    c = sorted({p * q * t for p in ps for q in ps for t in ps if p <= q <= t and p * q * t <= M})
    if len(c) >= n: yield "triples", rnd.sample(c, n)
def worst(V, n, starts=3):
    best = (0, None)
    for name, S in start_sets(n):
        val = -1
        for it in range(12):
            v, z = solve(V, S)
            if v <= val + 1e-7: break
            val = v
            w = z @ V0[:, 2:]
            S = list(np.argsort(-w, kind="stable")[:n] + 2)
        if val > best[0]: best = (val, name)
    return best
CS = [int(a) for a in sys.argv[3].split(",")] if len(sys.argv) > 3 else [2, 3, 5, 10, 20, 50]
print("M =", M, " primes:", len(pr))
for kind in (sys.argv[4].split(",") if len(sys.argv) > 4 else ("rand", "centre", "hostile")):
    V = window(kind)
    row = []
    for c in CS:
        n = M // c
        t, name = worst(V, n)
        row.append("n=M/%d: %.2f (%s)" % (c, t / n, name))
    print("%-8s worst tau*/n found:  %s" % (kind, "   ".join(row)), flush=True)
