"""Search for the counting lemma for general weights (exploration for Section 9.8).

For k >= 1 and a set Q of primes with integer weights c, let tau_Q(k) be the total weight of the "top run" of k:
write the prime factors of k in non-increasing order with multiplicity and take them while they are distinct primes
of Q (stop at the first prime factor that is not in Q or that repeats the previous one).

Candidate potentials tested against the exact (capped) recursion of hinge12.py, for every sub-instance (L, j, Q)
that the recursion visits:

   C1:  lam_minus(L, j; Q)  <=  #{k <= L : tau_Q(k) >= j+1}
   C2:  lam_plus (L, j; Q)  <=  nu(j; Q) + #{k <= L : tau_Q(k) >= j+1+D}          (nu = number of terminal sequences)
   C2b: lam_plus (L, j; Q)  <=  nu(j; Q) + #{k <= L : tau_Q(k) >= j+2}

usage: python hinge13.py [D] [n] [seed]
"""
import sys, random
from hinge01 import primes_upto
from hinge12 import W


def factor_desc(M):
    lpf = [0] * (M + 1)
    for p in range(2, M + 1):
        if lpf[p] == 0:
            for u in range(p, M + 1, p):
                lpf[u] = p                     # ends as the largest prime factor
    return lpf


def tau_tables(w, lpf):
    """T[i][l][L] = #{k <= L : tau_{P[:i]}(k) >= l}  for l = 1..3D, L <= cap[i]"""
    P, c, D = w.P, w.c, w.D
    idx = {p: t for t, p in enumerate(P)}
    top = max(w.cap) if w.cap else 0
    # run[k] = list of (index of prime) of the top run w.r.t. the full P; tau for prefix i = sum over run while index < i
    runs = [None] * (top + 1)
    for k in range(1, top + 1):
        r = []
        m = k
        prev = 0
        while m > 1:
            f = lpf[m]
            if f == prev or f not in idx:
                break
            r.append(idx[f])
            prev = f
            m //= f
            if m % f == 0:                     # f repeats: the run must stop before f
                r.pop()
                break
        runs[k] = r
    LV = 3 * D
    T = []
    for i in range(w.s):
        cap = w.cap[i]
        tabs = [[0] * (cap + 1) for _ in range(LV + 1)]
        acc = [0] * (LV + 1)
        for k in range(1, cap + 1):
            t = 0
            r = runs[k]
            if r and r[0] < i:                 # the largest prime factor must lie in the prefix; then all later ones do
                for a in r:
                    t += c[a]
            if t > LV:
                t = LV
            for l in range(1, t + 1):
                acc[l] += 1
            for l in range(1, LV + 1):
                tabs[l][k] = acc[l]
        T.append(tabs)
    return T


def nu(w, j, i, memo):
    """number of nonempty descending sequences in P[:i] whose elements except the last have total weight <= j"""
    key = (j, i)
    v = memo.get(key)
    if v is not None:
        return v
    tot = 0
    for a in range(i):
        tot += 1
        if w.c[a] <= j:
            tot += nu(w, j - w.c[a], a, memo)
    memo[key] = tot
    return tot


def main():
    D = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 60
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rng = random.Random(seed)
    pr = primes_upto(200)
    lpf = factor_desc(20000)
    tot1 = bad1 = tot2 = bad2 = bad2b = 0
    ex1, ex2 = [], []
    for _ in range(n):
        kind = rng.choice(("rand", "band", "small"))
        if kind == "rand":
            P = sorted(rng.sample(pr, rng.randint(3, 14)))
        elif kind == "band":
            b = rng.choice(pr[6:])
            a = rng.choice([1, 2, 4, 6, 10, int(b ** 0.5)])
            P = [p for p in pr if a < p <= b][:20]
        else:
            P = pr[:rng.randint(3, 10)]
        if len(P) < 2:
            continue
        mode = rng.choice(("uniform", "random", "twolevel"))
        if mode == "uniform":
            v = rng.randint(1, D)
            c = [v] * len(P)
        elif mode == "random":
            c = [rng.randint(1, D) for _ in P]
        else:
            c = [rng.choice((1, D)) for _ in P]
        M = rng.choice([200, 600, 2000, 6000, 20000])
        w = W(M, P, c, D)
        w.bound()
        T = tau_tables(w, lpf)
        memo = {}
        for (L, j, i), val in w.mm.items():
            tot1 += 1
            t = T[i][j + 1][L]
            if val > t:
                bad1 += 1
                if len(ex1) < 6:
                    ex1.append((M, w.P[:i], w.c[:i], "L=%d j=%d" % (L, j), "lam-=%d" % val, "T=%d" % t))
        for (L, j, i), val in w.mp.items():
            tot2 += 1
            nn = nu(w, j, i, memo)
            if val > nn + T[i][min(3 * D, j + 1 + D)][L]:
                bad2 += 1
                if len(ex2) < 6:
                    ex2.append((M, w.P[:i], w.c[:i], "L=%d j=%d" % (L, j), "lam+=%d" % val, "nu=%d" % nn, "T=%d" % T[i][min(3 * D, j + 1 + D)][L]))
            if val > nn + T[i][j + 2][L]:
                bad2b += 1
    print("D=%d: C1 checked on %d sub-instances, violated %d;  C2 on %d, violated %d;  C2b violated %d" % (D, tot1, bad1, tot2, bad2, bad2b))
    for e in ex1:
        print("   C1 fails:", e)
    for e in ex2:
        print("   C2 fails:", e)


if __name__ == "__main__":
    main()
