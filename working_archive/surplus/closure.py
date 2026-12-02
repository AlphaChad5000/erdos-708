"""closure.py -- window-free certificate for (M) at p = 19, decreasing order, surplus carried.
Pieces: co-cores n of an up-set U (n in U, n/P^-(n) not in U), piece n*{s : all primes <= P^-(n)}.
Piece value >= w(n) = F_{S(n)}(floor(L/n)),  S(n) = primes in (P^-(n), 19).
D(U) >= sum_{co-cores} w(n) = sum_{n in U} kappa(n),  kappa(n) = w(n) - sum_{primes r <= P^-(n)} w(n r).
(M) holds at L in every window if min over up-sets of sum kappa >= 0  (a minimum-closure / min-cut problem).
Usage: python closure.py L [L2 ...]"""
import sys, bisect, numpy as np, networkx as nx
P = [2, 3, 5, 7, 11, 13, 17]
def tnums(T, lim):
    xs = [1]
    for r in T:
        new = []
        for x in xs:
            y = x
            while y <= lim:
                new.append(y); y *= r
        xs = new
    return sorted(xs)
LIM = 10**9
TAB = {}
for i, r in enumerate(P):
    S = P[i+1:]; T = P[:i+1]
    d = np.load("d_19_%s.npy" % "_".join(map(str, S))) if S else np.zeros(1, dtype=np.int32)
    TAB[r] = (d, len(d), tnums(T, LIM))
def Fval(r, l):
    if l <= 0: return 0
    d, N, t = TAB[r]
    return bisect.bisect_right(t, l) - int(d[l % N])
def run(L, verbose=True):
    sm = tnums(P, L)
    lpf = {}
    for n in sm:
        if n == 1: continue
        for r in P:
            if n % r == 0: lpf[n] = r; break
    w = {n: Fval(lpf[n], L // n) for n in sm if n > 1}
    w[1] = len(sm)
    kappa = {}
    for n in sm:
        top = lpf.get(n, 10**9)
        kappa[n] = w[n] - sum(w.get(n * r, 0) for r in P if r <= top)
    # minimum-weight up-set (closed under multiplication by primes): min cut
    G = nx.DiGraph(); s, t = "s", "t"
    neg = 0
    for n in sm:
        k = kappa[n]
        if k < 0: G.add_edge(s, n, capacity=-k); neg += -k
        elif k > 0: G.add_edge(n, t, capacity=k)
        for r in P:
            if n * r <= L: G.add_edge(n, n * r)          # infinite capacity: n in U => n r in U
    cut, (Sside, Tside) = nx.minimum_cut(G, s, t)
    best = cut - neg                                       # min over up-sets of sum kappa
    U = sorted(x for x in Sside if x != s)
    if verbose:
        nb = [(n, L // n, w[n]) for n in sm if n > 1 and w[n] < 0]
        print("L=%d  smooth=%d  negative pieces possible=%d (total %d)  MIN over up-sets = %d  |U*|=%d"
              % (L, len(sm), len(nb), sum(x[2] for x in nb), best, len(U)), flush=True)
        if best < 0:
            gens = [n for n in U if not any(n % r == 0 and (n // r) in Sside for r in P)]
            print("   generators of a worst up-set:", gens[:40])
    return best
if __name__ == "__main__":
    for a in sys.argv[1:]:
        run(int(a))
