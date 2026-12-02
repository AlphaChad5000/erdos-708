"""Validation of centred_psi.py against two independent computations."""
import sys, math, random
import numpy as np
from sympy import primerange
sys.path.insert(0, __file__.rsplit("\\", 1)[0] if "\\" in __file__ else ".")
from centred_psi import PsiCounter, centred_profile, gen_smooth

ok = True
# 1. Psi by meet-in-the-middle vs the full list of smooth numbers, several splits.
for p, xmax in [(23, 10**9), (47, 10**9), (83, 10**8)]:
    primes = list(primerange(2, p))
    full = gen_smooth(primes, xmax)
    for k1 in [1, 3, len(primes) // 2, len(primes) - 1]:
        c = PsiCounter(p, xmax, k1=k1, verbose=False)
        for _ in range(40):
            x = random.randint(1, xmax)
            truth = int(np.searchsorted(full, np.uint64(x), side="right"))
            got = c.psi(x)
            if got != truth:
                ok = False; print("PSI MISMATCH", p, k1, x, got, truth)
print("1. Psi meet-in-the-middle vs full list:", "OK" if ok else "FAIL", flush=True)

# 2. E via the Psi formula vs the direct formula E = sum_{m<=X smooth}[Phi(a/m)+Phi(a'/m)-Phi(L/m)] (sieve).
def direct(p, L, t):
    primes = list(primerange(2, p))
    rough = np.ones(L + 1, dtype=np.uint8); rough[0] = 0
    for q in primes: rough[q::q] = 0
    Phi = np.cumsum(rough, dtype=np.int64)
    sm = gen_smooth(primes, L).astype(np.int64)
    X = L // t; a = (L - 1) // 2; a2 = L - 1 - a
    m = sm[sm <= X]
    E = int((Phi[a // m] + Phi[a2 // m] - Phi[L // m]).sum())
    A = int(np.searchsorted(sm, L, "right") - np.searchsorted(sm, X, "right"))
    return E, A
ok2 = True
for p, L, ts in [(23, 10**6, [100, 184, 400]), (47, 10**7, [200, 376, 1000]), (83, 10**7, [300, 1000, 3000]),
                 (113, 10**6, [500, 1500]), (199, 10**6, [800, 2400])]:
    res, _ = centred_profile(p, L, ts, verbose=False)
    for t in ts:
        d = direct(p, L, t)
        if (res[t][0], res[t][1]) != d:
            ok2 = False; print("E MISMATCH", p, L, t, res[t][:2], d)
print("2. Psi formula vs sieve formula:", "OK" if ok2 else "FAIL", flush=True)

# 3. Both vs brute force on the actual integers of a CRT-built centred window.
def mp(b, primes):
    m = 1
    for q in primes:
        while b % q == 0:
            b //= q; m *= q
    return m
ok3 = True
for p, L, ts in [(23, 3001, [30, 60, 184, 300]), (47, 6001, [60, 120, 376, 1000]), (61, 4000, [80, 488, 700])]:
    primes = list(primerange(2, p))
    N = 1
    for q in primes:
        e = 1
        while q ** e <= L: e += 1
        N *= q ** (e + 1)
    a = (L - 1) // 2; a2 = L - 1 - a
    J = range(N - a, N + a2 + 1)
    mJ = [mp(b, primes) for b in J]
    mu = [mp(u, primes) for u in range(1, L + 1)]
    res, _ = centred_profile(p, L, ts, verbose=False)
    for t in ts:
        X = L // t
        H = sum(1 for m in mJ if m > X)
        S = sum(1 for u in range(1, L + 1) if mu[u - 1] != u and mu[u - 1] > X)
        A = sum(1 for u in range(1, L + 1) if mu[u - 1] == u and u > X)
        E = S + A - H
        if (E, A) != res[t][:2]:
            ok3 = False; print("BRUTE MISMATCH", p, L, t, (E, A), res[t][:2])
    # sanity of the window model itself: m_p(N+i) == m_p(|i|) (and N counts as a host)
    for i in range(-a, a2 + 1):
        if i != 0 and mJ[i + a] != mp(abs(i), primes):
            ok3 = False; print("MODEL MISMATCH", p, i); break
print("3. Psi formula vs brute force on actual integers:", "OK" if ok3 else "FAIL", flush=True)
print("ALL OK" if (ok and ok2 and ok3) else "SOMETHING FAILED")
