# Referee check 3: try to break (H_2[P]) (0/1 weights) by search.
#   exact part : for (P, M) with P inside primes <= M and Q0 = prod p^{floor(log_p M)} <= QCAP, the exact minimum
#                over ALL windows x >= 0 of  D(x) = sum_{b in I}(Omega_P(b)-1)^+ - sum_{k<=M}(Omega_P(k)-2)^+ .
#                (D depends on x mod Q0 except through prime powers p^j > M; at most one multiple of such a power
#                 can lie in I, and the adversary can avoid it unless N(p^{j_p}) = p, which forces exactly one.)
#                Primes of P larger than M can only increase D, so P inside primes <= M is WLOG.
#   heuristic  : larger M and larger P, coordinate descent on the residues x mod p^{j_p}.
import numpy as np, sys, time, itertools, random
from math import prod

def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return [int(i) for i in np.nonzero(s)[0]]

def jp(p, M):
    j = 0
    while p ** (j + 1) <= M: j += 1
    return j

def lhs_stats(P, M):
    Om = np.zeros(M + 1, dtype=np.int16)
    for p in P:
        d = p
        while d <= M:
            Om[d::d] += 1; d *= p
    Om[0] = 0
    lhs = int(np.maximum(Om[1:] - 2, 0).sum())
    S0 = int((Om[1:] == 0).sum()); S2 = int((Om[1:] >= 2).sum())
    return lhs, S0, S2

def exact_min(P, M):
    Q0 = prod(p ** jp(p, M) for p in P)
    n = Q0 + M
    W = np.zeros(n + 1, dtype=np.int16)
    for p in P:
        for j in range(1, jp(p, M) + 1):
            W[p ** j::p ** j] += 1
    W[0] = 0
    cs = np.cumsum(np.maximum(W - 1, 0), dtype=np.int64)
    win = cs[M:M + Q0] - cs[:Q0]
    x = np.arange(Q0, dtype=np.int64)
    for p in P:
        d = p ** jp(p, M)
        Nd = (x + M) // d - x // d
        win = win + (Nd == p)
    a = int(win.argmin())
    return int(win[a]), a, Q0

def true_D(P, M, x):
    def Om(n):
        c = 0
        for p in P:
            while n % p == 0: n //= p; c += 1
        return c
    return sum(max(Om(b) - 1, 0) for b in range(x + 1, x + M + 1)) - sum(max(Om(k) - 2, 0) for k in range(1, M + 1))

def validate(rng):
    """the exact formula against direct evaluation with true Omega over a long range of x."""
    n = 0
    for _ in range(60):
        M = rng.randint(2, 26)
        pr = primes_upto(M)
        P = sorted(rng.sample(pr, min(len(pr), rng.randint(1, 3))))
        mn, a, Q0 = exact_min(P, M)
        lhs, _, _ = lhs_stats(P, M)
        if Q0 * max(P) > 40000: continue
        X = Q0 * max(P) * 2
        best = min(true_D(P, M, x) for x in range(0, X))
        assert best == mn - lhs, (P, M, best, mn - lhs)
        n += 1
    return n

def exact_part(MMAX, QCAP, tlimit):
    t0 = time.time()
    rng = random.Random(5)
    print("validation of the exact-minimum formula against true Omega on %d random (P,M): ok" % validate(rng))
    tot = 0; thick = 0; triv = 0; done = 0; skipped_big = 0; neg = 0
    gmin = None; gratio = None; zero_cases = 0; hist = {}; gdm = None
    windows = 0
    for M in range(2, MMAX + 1):
        pr = primes_upto(M)
        for k in range(1, len(pr) + 1):
            for c in itertools.combinations(pr, k):
                P = list(c); tot += 1
                lhs, S0, S2 = lhs_stats(P, M)
                if lhs == 0: triv += 1; continue
                Q0 = prod(p ** jp(p, M) for p in P)
                if Q0 > QCAP: skipped_big += 1; continue
                if time.time() - t0 > tlimit: skipped_big += 1; continue
                mn, a, _ = exact_min(P, M)
                D = mn - lhs; done += 1; windows += Q0
                if S2 >= S0: thick += 1
                if D < 0: neg += 1; print("COUNTEREXAMPLE to H_2[P]:", P, M, "x mod Q0 =", a, "D =", D)
                hist[D] = hist.get(D, 0) + 1
                if D == 0: zero_cases += 1
                if gmin is None or D < gmin[0]: gmin = (D, P, M, a, lhs, mn)
                r = mn / lhs
                if gratio is None or r < gratio[0]: gratio = (r, P, M, a, lhs, mn)
                if M >= 20 and (gdm is None or D / M < gdm[0]): gdm = (D / M, P, M, a, lhs, mn, S0, S2)
    print("exact part: M<=%d, QCAP=%d: (P,M) total %d; LHS=0 (trivial) %d; too big/timeout %d; minimised exactly %d (of which thick S2>=S0: %d); residue classes scanned %d"
          % (MMAX, QCAP, tot, triv, skipped_big, done, thick, windows))
    print("  counterexamples: %d ; smallest slack D=%s at P=%s M=%d x=%d (LHS=%d, min RHS=%d); #(P,M) with min slack 0 and LHS>0: %d" % (neg, gmin[0], gmin[1], gmin[2], gmin[3], gmin[4], gmin[5], zero_cases))
    print("  smallest ratio minRHS/LHS = %.4f at P=%s M=%d x=%d (LHS=%d, min RHS=%d)" % gratio)
    print("  smallest slack/M among M>=20, LHS>0 (D/M, P, M, x, LHS, minRHS, S0, S2):", gdm)
    print("  histogram of exact minimum slack (LHS>0):", sorted(hist.items())[:12])
    print("  %.1fs" % (time.time() - t0))

def heuristic_part(tlimit, seed):
    rng = random.Random(seed); nrng = np.random.default_rng(seed)
    t0 = time.time()
    allp = primes_upto(700)
    ninst = 0; nstarts = 0; neg = 0; gmin = None; gratio = None; grel = None; gdm = None
    ngap = 0; ggap = None; ggapD = None
    while time.time() - t0 < tlimit:
        M = rng.choice([rng.randint(30, 80), rng.randint(80, 200), rng.randint(200, 600)])
        pr = [p for p in allp if p <= M]
        mode = rng.randint(0, 6)
        if mode == 0: P = [p for p in pr if rng.random() < rng.choice([0.2, 0.4, 0.6])]
        elif mode == 1:
            lo = rng.choice([2, 3, 5, 7, 11, 13]); hi = rng.randint(lo + 5, M); P = [p for p in pr if lo <= p <= hi]
        elif mode == 2:
            u = rng.uniform(2.0, 4.5); P = [p for p in pr if p > M ** (1 / u)]
        elif mode == 3:
            P = [rng.choice([2, 3])] + [p for p in pr if p > rng.choice([5, 7, 11, 17]) and rng.random() < 0.7]
        elif mode == 4:
            lo = rng.choice([3, 5, 7]); P = [p for p in pr if p >= lo and p * p * lo <= M * rng.choice([1, 2, 4])]
        elif mode == 5:
            P = [p for p in pr if p >= 5 and rng.random() < 0.8][: rng.randint(3, 25)]
        else:
            P = [p for p in pr if p % 4 == rng.choice([1, 3]) or rng.random() < 0.1]
        P = sorted(set(P))
        if len(P) < 3: continue
        lhs, S0, S2 = lhs_stats(P, M)
        if lhs == 0: continue
        ninst += 1
        lamP = sum(1.0 / p for p in P)
        gap = (S2 < S0) and lamP > 0.5
        if gap: ngap += 1
        # pattern matrices
        pats = {}; forced = {}
        idx = np.arange(1, M + 1, dtype=np.int64)
        for p in P:
            j = jp(p, M); d = p ** j
            rho = np.arange(d, dtype=np.int64)[:, None] + idx[None, :]
            V = np.zeros((d, M), dtype=np.int16)
            for jj in range(1, j + 1): V += (rho % (p ** jj) == 0)
            pats[p] = V
            xr = np.arange(d, dtype=np.int64)
            forced[p] = (((xr + M) // d - xr // d) == p).astype(np.int64)
        nst = 3 if M > 200 else 6
        for st in range(nst):
            nstarts += 1
            if st == 0: res = {p: (-(M // 2)) % (p ** jp(p, M)) for p in P}
            elif st == 1: res = {p: 0 for p in P}
            else: res = {p: rng.randrange(p ** jp(p, M)) for p in P}
            c = np.zeros(M, dtype=np.int16)
            for p in P: c += pats[p][res[p]]
            improved = True; sweeps = 0
            while improved and sweeps < 12:
                improved = False; sweeps += 1
                order = P[:]; rng.shuffle(order)
                for p in order:
                    c0 = c - pats[p][res[p]]
                    sc = np.maximum(c0[None, :] + pats[p] - 1, 0).sum(axis=1) + forced[p]
                    cur = sc[res[p]]
                    b = int(sc.argmin())
                    if sc[b] < cur:
                        res[p] = b; improved = True
                    c = c0 + pats[p][res[p]]
            rhs = int(np.maximum(c - 1, 0).sum()) + sum(int(forced[p][res[p]]) for p in P)
            D = rhs - lhs
            if D < 0:
                neg += 1; print("COUNTEREXAMPLE to H_2[P] (heuristic):", P, M, res, D)
            if gmin is None or D < gmin[0]: gmin = (D, P, M, lhs, rhs, S0, S2)
            if gratio is None or rhs / lhs < gratio[0]: gratio = (rhs / lhs, P, M, lhs, rhs, S0, S2)
            if lhs >= 10 and (grel is None or D / lhs < grel[0]): grel = (D / lhs, P, M, lhs, rhs, S0, S2)
            if gdm is None or D / M < gdm[0]: gdm = (D / M, P, M, lhs, rhs, S0, S2)
            if gap and lhs >= 5 and (ggap is None or rhs / lhs < ggap[0]): ggap = (rhs / lhs, P, M, lhs, rhs, S0, S2, round(lamP, 4))
            if gap and (ggapD is None or D < ggapD[0]): ggapD = (D, P, M, lhs, rhs, S0, S2, round(lamP, 4))
    print("heuristic part (seed %d): instances (P,M) with LHS>0: %d, descents: %d, counterexamples: %d, %.1fs" % (seed, ninst, nstarts, neg, time.time() - t0))
    print("  smallest slack found:", gmin)
    print("  smallest ratio RHS/LHS found:", gratio)
    print("  smallest slack/LHS among LHS>=10:", grel)
    print("  smallest slack/M (D/M, P, M, LHS, RHS, S0, S2):", gdm)
    print("  GAP regime (S2<S0 and sum 1/p > 1/2): instances %d" % ngap)
    print("    smallest RHS/LHS with LHS>=5 (ratio, P, M, LHS, RHS, S0, S2, lam):", ggap)
    print("    smallest slack D (D, P, M, LHS, RHS, S0, S2, lam):", ggapD)

if __name__ == "__main__":
    if sys.argv[1] == 'exact': exact_part(int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]))
    else: heuristic_part(float(sys.argv[2]), int(sys.argv[3]))
