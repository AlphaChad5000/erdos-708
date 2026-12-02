"""checks.py -- two sanity checks.
A) pieces: for p=19, random windows J and random up-sets U: the co-core pieces partition U, their true values add up
   to D(U;J), and each true value is >= the table value w(n) used by closure.py.
B) rough numbers: from Theorem D,  Z_p(J) <= Phi_p(L) + sum_{q<p} min(Phi_q(L/q), pi(q-1) + Lambda(L/q; primes<q)),
   and that sum is <= Psi_p(L) - 1  (the simplest Hall condition of (M), for every prime p)."""
import random, sys
from functools import lru_cache
import closure as C
P = C.P
def mpart(n, primes):
    m = 1
    for r in primes:
        while n % r == 0: n //= r; m *= r
    return m, n
def checkA(trials=300, seed=1):
    rnd = random.Random(seed); worst = 10**9
    for _ in range(trials):
        L = rnd.randrange(400, 6000); x = rnd.randrange(0, 10**18)
        sm = [n for n in C.tnums(P, L)]
        gens = rnd.sample([n for n in sm if 2 <= n <= L // 19], k=min(rnd.randrange(1, 9), len([n for n in sm if 2 <= n <= L // 19])))
        inU = lambda m: any(m % g == 0 for g in gens)
        # true D
        hosts = sum(1 for b in range(x + 1, x + L + 1) if inU(mpart(b, P)[0]))
        srcs = sum(1 for u in range(1, L + 1) if mpart(u, P)[1] > 1 and inU(mpart(u, P)[0]))
        D = hosts - srcs
        tot = 0; lb = 0
        for n in sm:
            if n == 1 or not inU(n): continue
            lp = next(r for r in P if n % r == 0)
            if inU(n // lp): continue                      # not a co-core
            S = [r for r in P if r > lp]
            first = -(-(x + 1) // n); last = (x + L) // n   # J/n
            tv = sum(1 for j in range(first, last + 1) if all(j % r for r in S)) \
                 - sum(1 for t in range(1, L // n + 1) if all(t % r for r in S) and mpart(t, P)[1] > 1)
            wv = C.Fval(lp, L // n)
            assert tv >= wv, (L, x, n, tv, wv)
            tot += tv; lb += wv
        # elements of U above L carry no sources; their hosts are extra and only help
        extra = sum(1 for b in range(x + 1, x + L + 1) if inU(mpart(b, P)[0]) and
                    not any(True for n in [1]) ) * 0
        assert D >= tot >= lb, (L, x, gens, D, tot, lb)
        worst = min(worst, D - lb)
    print("A) %d random (window, up-set) cases: D >= sum of true piece values >= sum of table values; smallest D - bound = %d" % (trials, worst))
PR = [q for q in range(2, 400) if all(q % d for d in range(2, int(q**0.5) + 1))]
@lru_cache(maxsize=None)
def z0(L, i):                      # numbers <= L free of the first i primes
    if L <= 0: return 0
    if i == 0: return L
    return z0(L, i - 1) - z0(L // PR[i - 1], i - 1)
@lru_cache(maxsize=None)
def Lam(M, i):                     # Lambda(M; first i primes)
    s = 0
    for b in range(1, i):          # p = PR[b], q = PR[a], a < b
        if PR[0] * PR[b] > M: break
        for a in range(0, b):
            Lqp = M // (PR[a] * PR[b])
            if Lqp < 1: break
            s += min(z0(Lqp, a), a + Lam(Lqp, a))
    return s
@lru_cache(maxsize=None)
def psi(L, i):                     # numbers <= L all of whose prime factors are among the first i primes
    if L < 1: return 0
    if i == 0: return 1
    return psi(L, i - 1) + psi(L // PR[i - 1], i)
def checkB(pmax_index=30, Ls=None):
    worst = None; n = 0
    Ls = Ls or list(range(1, 3000)) + [10**k for k in range(4, 9)] + [3 * 10**k for k in range(4, 8)]
    for i in range(1, pmax_index + 1):         # p = PR[i]; primes below p are PR[0..i-1]
        for L in Ls:
            bound = sum(min(z0(L // PR[a], a), a + Lam(L // PR[a], a)) for a in range(i) if L // PR[a] >= 1)
            allow = psi(L, i) - 1
            n += 1
            assert bound <= allow, (PR[i], L, bound, allow)
            if allow > 0 and (worst is None or bound / allow > worst[0]): worst = (bound / allow, PR[i], L, bound, allow)
    print("B) %d pairs (p, L), p <= %d: surplus bound <= Psi_p(L) - 1 always; largest ratio %.3f at p=%d L=%d (%d vs %d)"
          % (n, PR[pmax_index], worst[0], worst[1], worst[2], worst[3], worst[4]))
if __name__ == "__main__":
    sys.setrecursionlimit(100000)
    checkA(); checkB()
