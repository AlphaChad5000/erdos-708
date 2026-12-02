# Test 5: miscellaneous direct checks, all from the definitions.
#  ident   : Lemmas 9.1, 9.2, 9.7, 9.8, 9.11 as identities/inequalities on random windows
#  omegaBF : Omega-version (H_2[P]) brute force over all x in [0,X) for small P
#  centre  : windows containing a common multiple B of high prime powers (omega(B+j)=omega(|j|))
#  sieve   : "every window of length L has >= z0(L;Q) - |Q| - Lambda(L;Q) integers free of Q", all x mod prod(Q)
#  cor91   : S2 >= S0 for P={2,3,5}, 4 <= M <= 60000
import sys, time, random, math, itertools
import numpy as np
from ref_common import primes_upto, omega_arr, bigomega_arr, Lam_def, U_def, zc_def, z0_def

mode = sys.argv[1]
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
TLIM = float(sys.argv[3]) if len(sys.argv) > 3 else 300
rng = random.Random(seed)
T0 = time.time()
pr = primes_upto(2000)


def facP(m, P):
    """(omega_P, Omega_P) of m by trial division"""
    w = W = 0
    for p in P:
        if m % p == 0:
            w += 1
            while m % p == 0:
                m //= p
                W += 1
    return w, W


if mode == 'ident':
    n = 0
    bad = 0
    while time.time() - T0 < TLIM and n < 6000:
        k = rng.randint(1, 8)
        P = tuple(sorted(rng.sample(pr[:rng.choice([8, 15, 40])], k)))
        M = rng.randint(1, rng.choice([30, 200, 800]))
        x = rng.choice([0, rng.randint(0, 50), rng.randint(0, 10 ** 6), rng.randint(0, 10 ** 15),
                        math.prod(P) * rng.randint(1, 1000) - rng.randint(0, M)])
        x = max(x, 0)
        I = range(x + 1, x + M + 1)
        fI = [facP(b, P) for b in I]
        fK = [facP(kk, P) for kk in range(1, M + 1)]
        # Lemma 9.1
        lhsOm = sum(max(W - 1, 0) for w, W in fI) - sum(max(W - 2, 0) for w, W in fK)
        E = 0
        E1 = 0
        for p in P:
            d = p
            while d <= x + M:
                N = (x + M) // d - x // d
                E += N - M // d
                if d == p:
                    E1 += N - M // d
                d *= p
        SI = sum(1 for w, W in fI if W == 0)
        S0 = sum(1 for w, W in fK if W == 0)
        S2 = sum(1 for w, W in fK if W >= 2)
        ok = (lhsOm == E + SI - S0 + S2)
        # Lemma 9.2
        Delta = sum(max(w - 1, 0) for w, W in fI) - sum(max(w - 2, 0) for w, W in fK)
        ok &= (lhsOm >= Delta)
        # Lemma 9.7 and 9.11
        s97 = 0
        s0 = s1 = 0
        for i, q in enumerate(P):
            Q = P[:i]
            for p in P[i + 1:]:
                d = q * p
                quot = [b // d for b in I if b % d == 0]
                assert len(quot) >= M // d and all(quot[j + 1] == quot[j] + 1 for j in range(len(quot) - 1))
                Z = sum(1 for c in quot if all(c % r for r in Q))
                z = zc_def(M // d, Q)
                s97 += Z - z[1]
                s0 += z[0]
                s1 += z[1]
        zM = zc_def(M, P)
        ok &= (s97 == Delta)
        ok &= (s0 == sum(max(w - 1, 0) for w, W in fK)) and (s1 == sum(max(w - 2, 0) for w, W in fK))
        ok &= (s0 - s1 == zM[2])
        # Lemma 9.8 for (J,Q) = (I,P)
        Z = sum(1 for w, W in fI if w == 0)
        ok &= (Z == zM[0] - zM[2] - E1 + Delta) and 0 <= E1 <= len(P)
        # Theorem D / E
        lam = Lam_def(M, P)
        U, _ = U_def(M, P)
        ok &= (Delta >= zM[2] - lam >= zM[2] - U >= 0)
        if not ok:
            bad += 1
            print('IDENTITY/INEQUALITY FAILS', P, M, x, flush=True)
        n += 1
    print('ident: instances', n, 'bad', bad, 'time', round(time.time() - T0, 1))

elif mode == 'omegaBF':
    # Omega-version over all x in [0, X)
    X = 12_000_000
    sets = [(2,), (2, 3), (2, 5), (3, 5), (2, 3, 5), (2, 3, 7), (3, 5, 7), (2, 3, 5, 7), (2, 5, 7), (3, 7, 11),
            (2, 3, 5, 7, 11), (5, 7, 11), (3, 5, 7, 11), (2, 3, 5, 7, 11, 13), (5, 7, 11, 13), (7, 11, 13),
            (3, 5, 7, 11, 13, 17), (2, 7, 11, 13), (3, 5, 11), (2, 3, 11, 13)]
    Mmax = 420
    cases = viol = tight = 0
    mind = 10 ** 9
    for P in sets:
        if time.time() - T0 > TLIM:
            print('time limit before', P)
            break
        Om = bigomega_arr(P, X + Mmax, np.int8)
        f = np.maximum(Om.astype(np.int32) - 1, 0)
        cs = np.zeros(X + Mmax + 1, dtype=np.int64)
        np.cumsum(f[1:], out=cs[1:])
        g = np.cumsum(np.maximum(Om[:Mmax + 1].astype(np.int64) - 2, 0))
        Ms = list(range(1, 131)) + sorted(rng.sample(range(131, Mmax + 1), 25))
        for M in Ms:
            S = cs[M:M + X] - cs[0:X]
            d = int(S.min()) - int(g[M])
            cases += 1
            if d < 0:
                viol += 1
                print('VIOLATION H_2 (Omega)', P, M, d, int(S.argmin()), flush=True)
            if d == 0:
                tight += 1
            mind = min(mind, d)
    print('omegaBF: X', X, 'cases', cases, 'viol', viol, 'tight(=0)', tight, 'min', mind, 'time', round(time.time() - T0, 1))

elif mode == 'centre':
    # window = B + {-c+1, ..., M-c}, B divisible by p^{e_p} (p^{e_p} > M) for all p in P.
    # Omega_P(B+j) = Omega_P(|j|) for 0<|j|<=M ; Omega_P(B) >= sum e_p.
    cases = viol = 0
    minratio = (float('inf'),)
    Mmax = 2_000_000
    fams = [('all', pr), ('odd', pr[1:]), ('ge5', pr[2:]), ('ge7', pr[3:]), ('band(7,900]', [p for p in pr if 7 < p <= 900]),
            ('band(7,2000]', [p for p in pr if 7 < p <= 2000]), ('band(10,100]', [p for p in pr if 10 < p <= 100]),
            ('band(3,50]', [p for p in pr if 3 < p <= 50]), ('{2}', [2]), ('{2,3}', [2, 3]), ('{3,5,7}', [3, 5, 7]),
            ('band(20,300]', [p for p in pr if 20 < p <= 300]), ('band(100,2000]', [p for p in pr if 100 < p <= 2000]),
            ('rand.5', [p for p in pr if rng.random() < .5]), ('rand.3ge7', [p for p in pr if p >= 7 and rng.random() < .3])]
    for nm, P in fams:
        Om = bigomega_arr(P, Mmax, np.int32)
        F = np.cumsum(np.maximum(Om - 1, 0).astype(np.int64))   # F[j] = sum_{1<=i<=j}(Om(i)-1)^+ , F[0]=0
        G = np.cumsum(np.maximum(Om - 2, 0).astype(np.int64))
        Ms = list(range(1, 3000)) + sorted(rng.sample(range(3000, Mmax), 400))
        for M in Ms:
            eB = 0
            for p in P:
                e = 1
                while p ** e <= M:
                    e += 1
                eB += e
            c = np.arange(1, M + 1)
            R = F[c - 1] + F[M - c] + max(eB - 1, 0)
            d = int(R.min()) - int(G[M])
            cases += 1
            if d < 0:
                viol += 1
                print('VIOLATION centred', nm, M, d, flush=True)
            if G[M] > 0 and R.min() / G[M] < minratio[0]:
                minratio = (float(R.min() / G[M]), nm, M, int(R.min()), int(G[M]))
    print('centre: cases', cases, 'viol', viol, 'minratio', minratio, 'time', round(time.time() - T0, 1))

elif mode == 'sieve':
    # min over all windows J of length L of Z(J;Q) versus z0(L;Q) - |Q| - Lambda(L;Q)
    base = [p for p in pr if p <= 31]
    cases = viol = tight = 0
    for k in range(1, 8):
        for Q in itertools.combinations(base, k):
            N = math.prod(Q)
            if N > 600000 or time.time() - T0 > TLIM:
                continue
            Lmax = 400
            w = omega_arr(Q, N + Lmax)
            free = (w == 0).astype(np.int64)
            cs = np.zeros(N + Lmax + 1, dtype=np.int64)
            np.cumsum(free[1:], out=cs[1:])
            for L in range(1, Lmax + 1, 1 if N < 40000 else 7):
                mn = int((cs[L:L + N] - cs[0:N]).min())
                bound = z0_def(L, Q) - len(Q) - Lam_def(L, Q)
                cases += 1
                if mn < bound:
                    viol += 1
                    print('VIOLATION sieve bound', Q, L, mn, bound, flush=True)
                if mn == bound:
                    tight += 1
    print('sieve: cases', cases, 'viol', viol, 'tight', tight, 'time', round(time.time() - T0, 1))

elif mode == 'cor91':
    P = (2, 3, 5)
    Mmax = 60000
    Om = bigomega_arr(P, Mmax, np.int32)
    S0 = np.cumsum(Om == 0)
    S0[0] = 0
    S0 = np.cumsum((Om == 0)[1:].astype(np.int64))
    S2 = np.cumsum((Om >= 2)[1:].astype(np.int64))
    badM = [M for M in range(4, Mmax + 1) if S2[M - 1] < S0[M - 1]]
    print('cor91: M in 4..60000 with S2<S0 for P={2,3,5}:', badM[:20], 'count', len(badM))
    print('        M in 1..3:', [(M, int(S0[M - 1]), int(S2[M - 1])) for M in (1, 2, 3)])
    per = int(np.count_nonzero(Om[1:901] >= 2))
    print('        #k<=900 with Omega>=2:', per)
