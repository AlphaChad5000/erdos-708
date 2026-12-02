# Direct check of the middle step of Prop C: Z_p(K) >= Phi_p(l) - |Q| - Lambda(l;Q) and |Q| + Lambda(l;Q) <= Psi_p(l) - 1 for l >= p.
import random, math
from functools import lru_cache
PR = [q for q in range(2, 400) if all(q % d for d in range(2, int(q**0.5) + 1))]

@lru_cache(maxsize=None)
def z0(L, nq):                      # u <= L free of the first nq primes
    Q = PR[:nq]
    return sum(1 for u in range(1, L + 1) if all(u % q for q in Q))

@lru_cache(maxsize=None)
def Lam(M, nP):                     # Lambda(M; first nP primes), by the recursion of the Definition
    tot = 0
    for i in range(nP):
        for k in range(i + 1, nP):
            L = M // (PR[i] * PR[k])
            if L >= 1: tot += min(z0(L, i), i + Lam(L, i))
    return tot

rng = random.Random(7); bad = 0; n = 0; tight = 0
for nP in range(0, 16):
    p = PR[nP]; Q = PR[:nP]
    for l in sorted(set(list(range(p, 3 * p + 2)) + [p * p, 2 * p * p + 1] + [rng.randrange(p, 2500) for _ in range(8)])):
        Phi = z0(l, nP); La = Lam(l, nP)
        Psi = sum(1 for u in range(1, l + 1) if max([q for q in PR if u % q == 0] + [1]) < p)
        if nP + La > Psi - 1: bad += 1; print("BAD count", p, l, nP, La, Psi)
        prim = math.prod(Q)
        xs = [0, 1, prim, max(0, prim - l), max(0, prim - l // 2), prim + 1] + [rng.randrange(0, 10**9) for _ in range(12)]
        for x in xs:
            Z = sum(1 for b in range(x + 1, x + l + 1) if all(b % q for q in Q))
            n += 1
            if Z < Phi - nP - La: bad += 1; print("BAD Z", p, l, x, Z, Phi, nP, La)
            if Z == Phi - nP - La: tight += 1
print("Lambda check: windows", n, "violations", bad, "equality cases", tight)
