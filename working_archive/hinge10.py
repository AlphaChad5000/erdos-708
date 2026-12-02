"""Checks for Section 9.7 (Theorem D and Theorem E: the 0/1 hinge inequality for every set of primes).

Definitions (P finite set of primes, P_<q = primes of P below q, n_q = #P_<q, z0(L;Q) = #{u<=L free of Q}):

  Lambda(M;P) = sum_{q<p in P, L=floor(M/qp)>=1} min( z0(L;P_<q), n_q + Lambda(L;P_<q) )
  U(M;P)      = sum_{q<p in P, L=floor(M/qp)>=1} [ min( z0(L;P_<q), n_q ) + U(L;P_<q) ]
              = sum over D subset of P, |D| even >= 2, prod(D) <= M of  m_D = min(n_r, z0(L_D;P_<r)),
                r = min D, L_D = floor(M/prod D).

Claims checked here:
  (A) Delta(I;P) >= z2(M;P) - Lambda(M;P) for EVERY window I of length M        (exhaustive over x mod prod P)
  (B) Lambda <= U <= z2
  (C) the explicit injection: (D, i) -> prod(D) * v_i, v_i the i-th smallest element of
        V(D) = {u <= L_D : every prime factor of u is < min D, at most one prime of P divides u};
      |V(D)| >= m_D, the images are distinct, are <= M and have at least two primes from P.

usage: python hinge10.py exh            exhaustive windows, small sets
       python hinge10.py inj [size]     explicit injection on random/band/tuned instances
       python hinge10.py big [size]     (B) only, larger instances
"""
import sys, random, itertools
from hinge01 import primes_upto
from hinge08 import Inst, make, top_counts


def U_of(I, L, i, memo):
    """U(L; P[:i])"""
    P = I.P
    if i < 2 or L < P[0] * P[1]:
        return 0
    key = (L, i)
    v = memo.get(key)
    if v is not None:
        return v
    tot = 0
    for a in range(1, i - 1):
        q = P[a]
        if q * P[a + 1] > L:
            break
        for b in range(a + 1, i):
            L2 = L // (q * P[b])
            if L2 == 0:
                break
            z = I.cum0[a][L2]
            tot += (a if a < z else z) + U_of(I, L2, a, memo)
    memo[key] = tot
    return tot


def injection_check(M, P):
    """build the injection explicitly; return (U, number of images, ok)"""
    P = sorted(P)
    s = len(P)
    om = bytearray(M + 1)
    lpf = [1] * (M + 1)                      # largest prime factor
    for p in range(2, M + 1):
        if lpf[p] == 1:
            for u in range(p, M + 1, p):
                lpf[u] = p
    for p in P:
        for u in range(p, M + 1, p):
            om[u] += 1
    # z0 prefix tables: z0(L; P[:a])
    def z0(L, a):
        c = 0
        for u in range(1, L + 1):
            if all(u % r for r in P[:a]):
                c += 1
        return c
    seen = set()
    total = 0
    ok = True
    # enumerate even subsets D in decreasing order of elements: choose indices i1 > i2 > ... (largest first)
    def rec(prod, last_idx, size):
        nonlocal total, ok
        if size >= 2 and size % 2 == 0:
            a = last_idx                      # index of min D ; n_r = a
            if a >= 1:
                L = M // prod
                r = P[a]
                m = min(a, z0(L, a))
                if m:
                    V = [u for u in range(1, L + 1) if lpf[u] < r and om[u] <= 1]
                    if len(V) < m:
                        ok = False
                        return
                    for u in V[:m]:
                        k = prod * u
                        if k > M or k in seen or om[k] < 2:
                            ok = False
                        seen.add(k)
                    total += m
        for j in range(last_idx - 1, -1, -1):
            if prod * P[j] > M:
                continue
            rec(prod * P[j], j, size + 1)
    for j in range(s - 1, -1, -1):
        if P[j] <= M:
            rec(P[j], j, 1)
    return total, len(seen), ok


def run_exh():
    pr = primes_upto(23)
    cases = bad = 0
    tight = None
    for k in range(2, 7):
        for P in itertools.combinations(pr, k):
            N = 1
            for p in P:
                N *= p
            if N > 250000:
                continue
            # f(b) = (omega(b)-1)^+ over one period, extended
            top = 160
            om = bytearray(N + top + 1)
            for p in P:
                for u in range(p, N + top + 1, p):
                    om[u] += 1
            pre = [0] * (N + top + 1)
            acc = 0
            for b in range(1, N + top + 1):
                t = om[b]
                if t > 1:
                    acc += t - 1
                pre[b] = acc
            for M in list(range(1, 61)) + [77, 90, 105, 120, 143, 150]:
                z0, z2, F = top_counts(M, list(P))
                I = Inst(M, list(P))
                lam = I.lam(M, len(P))
                mn = min(pre[x + M] - pre[x] for x in range(N)) - F
                cases += 1
                if mn < z2 - lam:
                    bad += 1
                    print("  VIOLATION", M, P, mn, z2, lam)
                if z2 and (tight is None or mn - (z2 - lam) < tight[0]):
                    tight = (mn - (z2 - lam), M, P, mn, z2, lam)
    print("exhaustive: %d (P, M) cases, every window position; Delta_min < z2 - Lambda in %d" % (cases, bad))
    print("  smallest gap Delta_min - (z2 - Lambda):", tight)


def run_inj(size):
    rng = random.Random(5)
    n = bad = 0
    worst = None
    inst = []
    pr = primes_upto(200)
    for _ in range(size):
        M = rng.randint(30, 6000)
        k = rng.randint(3, 14)
        inst.append((M, sorted(rng.sample(pr[:rng.choice([8, 12, 20, 46])], min(k, 8)))))
    for a, b in ((1, 13), (1, 31), (2, 47), (4, 61), (6, 97), (10, 113)):
        P = [p for p in pr if a < p <= b]
        for M in (500, 1500, 4000, 9000):
            inst.append((M, P))
    for (M, P) in inst:
        z0, z2, F = top_counts(M, P)
        I = Inst(M, P)
        lam = I.lam(M, len(I.P))
        U = U_of(I, M, len(I.P), {})
        tot, nim, ok = injection_check(M, P)
        n += 1
        if not ok or tot != U or nim != U or not (lam <= U <= z2):
            bad += 1
            print("  PROBLEM", M, P, "U", U, "enumerated", tot, "images", nim, "ok", ok, "Lambda", lam, "z2", z2)
        if z2 and (worst is None or U / z2 > worst[0]):
            worst = (round(U / z2, 4), M, P[0], P[-1], len(P), lam, U, z2)
    print("injection: %d instances; problems: %d; largest U/z2: %s" % (n, bad, worst))


def run_big(size):
    rng = random.Random(9)
    n = bad = 0
    worst = None
    for fam in ("rand", "band", "tune", "allprimes"):
        for (M, P) in make(fam, size if fam != "allprimes" else 100000, rng):
            z0, z2, F = top_counts(M, P)
            I = Inst(M, P)
            lam = I.lam(M, len(I.P))
            U = U_of(I, M, len(I.P), {})
            n += 1
            if not (lam <= U <= z2):
                bad += 1
                print("  PROBLEM", fam, M, P[0], P[-1], len(P), lam, U, z2)
            if z2 and (worst is None or U / z2 > worst[0]):
                worst = (round(U / z2, 4), fam, M, P[0], P[-1], len(P), lam, U, z2)
    print("big: %d instances; Lambda <= U <= z2 violated in %d; largest U/z2: %s" % (n, bad, worst))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "inj"
    size = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    if mode == "exh":
        run_exh()
    elif mode == "inj":
        run_inj(size)
    else:
        run_big(size)
