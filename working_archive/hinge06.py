"""Checks for Section 9.6 of the note (Theorem C and the bound behind it).

Notation: P a finite set of primes, M >= 1, I = (x, x+M] a window.
  Delta(I;P) = sum_{b in I} (omega_P(b)-1)^+  -  sum_{k<=M} (omega_P(k)-2)^+ .
For q < p in P:  L = floor(M/(q p)),  n_q = #{r in P : r < q},  Q = {r in P : r < q},
  Ssub(q,p) = sum over k <= M with smallest P-prime q and p | k of (omega_P(k) - 2),
  d(q,p)    = z0(L;Q) - z2(L;Q)      (z0: no prime of Q divides u; z2: at least two do; u <= L).
A pair is "good" if L >= q and "bad" if 1 <= L < q.

Claims tested:
 (1) identity   sum_{q<p} (L - Ssub(q,p)) = sum_{k<=M} phi(omega_P(k)),  phi(t) = (t-1)(4-t)/2 for t >= 1, phi(0) = 0;
 (2) Ssub(q,p) <= sum_{r in P, r>q, r != p} floor(L/r), and Ssub(q,p) = 0 for bad pairs;
 (3) the bound   Delta(I;P) >= Rstar(M;P) := sum_{good} (L - n_q - Ssub) + sum_{bad} (L - d)
     in actual windows (the proof derives it from Delta >= 0 for shorter windows, so it should hold whenever the
     inequality itself holds for all shorter windows -- conjecturally always);
 (4) for sets with sum 1/p <= 1: every good pair has L - n_q - Ssub > 0 and every bad pair L - d >= 0, so Rstar >= 0;
 (5) the dichotomy: z2(M;P) >= z0(M;P)  or  Rstar(M;P) >= 0   (searched for counterexamples).

usage: python hinge06.py family [size] [seed]        family = small | rand | band | tune | thin1
"""
import sys, random, itertools
from hinge01 import primes_upto, crt_window


def analyse(M, P):
    P = sorted(P)
    s = len(P)
    om = bytearray(M + 1)
    for p in P:
        if p > M:
            break
        for u in range(p, M + 1, p):
            om[u] += 1
    z0 = om.count(0) - 1
    z1 = om.count(1)
    z2 = M - z0 - z1
    F = 0
    phi_sum = 0
    for t in range(1, max(om) + 1):
        c = om.count(t)
        phi_sum += c * (t - 1) * (4 - t) // 2
        if t >= 3:
            F += (t - 2) * c
    # Ssub
    Ssub = {}
    for k in range(2, M + 1):
        t = om[k]
        if t >= 3:
            pr = [p for p in P if k % p == 0]
            q = pr[0]
            for p in pr[1:]:
                Ssub[(q, p)] = Ssub.get((q, p), 0) + (t - 2)
    # prefix tables for d(q,p): for each q, omega w.r.t. P_{<q} on [1, Lq], Lq = M // (q * next prime)
    T2 = 0
    good_sum = 0
    bad_sum = 0
    ok_ident = 0
    viol2 = 0
    min_good = None
    min_bad = None
    pref = bytearray(1)
    Lmax = M // (P[0] * P[1]) if s >= 2 else 0
    pref = bytearray(Lmax + 1)
    for i, q in enumerate(P):
        if i + 1 < s:
            Lq = M // (q * P[i + 1])
        else:
            Lq = 0
        if Lq >= 1:
            # cumulative counts of omega_{P<q} == 0 and >= 2 up to Lq
            c0 = [0] * (Lq + 1)
            c2 = [0] * (Lq + 1)
            a = b = 0
            for u in range(1, Lq + 1):
                v = pref[u]
                if v == 0:
                    a += 1
                elif v >= 2:
                    b += 1
                c0[u] = a
                c2[u] = b
            for j in range(i + 1, s):
                p = P[j]
                L = M // (q * p)
                if L == 0:
                    break
                T2 += L
                ss = Ssub.get((q, p), 0)
                ok_ident += L - ss
                ub = 0
                for r in P[i + 1:]:
                    if r > L:
                        break
                    if r != p:
                        ub += L // r
                if ss > ub:
                    viol2 += 1
                if L >= q:
                    v = L - i - ss
                    good_sum += v
                    if min_good is None or v < min_good:
                        min_good = v
                else:
                    if ss != 0:
                        viol2 += 1
                    d = c0[L] - c2[L]
                    v = L - d
                    bad_sum += v
                    if min_bad is None or v < min_bad:
                        min_bad = v
        for u in range(q, Lmax + 1, q):
            pref[u] += 1
    return dict(z0=z0, z2=z2, F=F, phi=phi_sum, ident=ok_ident, viol2=viol2, Rstar=good_sum + bad_sum,
                min_good=min_good, min_bad=min_bad, T2=T2)


def delta_window(M, x, P, F):
    cnt = bytearray(M + 1)
    for p in P:
        first = (-x) % p
        if first == 0:
            first = p
        for i in range(first, M + 1, p):
            cnt[i] += 1
    tot = 0
    for t in range(2, max(cnt) + 1):
        tot += (t - 1) * cnt.count(t)
    return tot - F


def make(fam, size, rng):
    out = []
    if fam == "small":
        pr = primes_upto(31)
        for M in list(range(8, 90)) + list(range(90, size + 1, 13)):
            for k in range(2, len(pr) + 1):
                for P in itertools.combinations(pr, k):
                    out.append((M, list(P)))
        return out
    pr = primes_upto(1000)
    for _ in range(size):
        if fam == "rand":
            M = rng.randint(30, 60000)
            k = rng.randint(2, min(len(pr), rng.choice([3, 4, 6, 10, 20, 60, 150])))
            P = sorted(rng.sample(pr, k))
        elif fam == "band":
            b = rng.choice(pr[4:])
            a = rng.choice([1, 2, 3, 4, 6, int(b ** (1 / 3)), int(b ** 0.4), int(b ** 0.5), int(b ** 0.7), b // 2])
            P = [p for p in pr if a < p <= b]
            M = int(max(30, min(300000, rng.choice([b * b * 1.5, b ** 2.5, b ** 3, b ** 3 * 4, rng.uniform(100, 3e5)]))))
        elif fam == "tune":
            b = rng.choice([p for p in pr if p >= 20])
            lam = rng.uniform(0.6, 1.6)
            s, band = 0.0, []
            for p in reversed([p for p in pr if p <= b]):
                if s >= lam:
                    break
                band.append(p)
                s += 1.0 / p
            P = sorted(band)
            M = int(min(300000, b ** rng.uniform(1.5, 3.3)))
        else:                                     # thin1: sum 1/p <= 1, as close to 1 as the greedy choice allows
            M = rng.randint(30, 200000)
            cand = [p for p in pr if p <= M]
            if rng.random() < 0.5:
                cand.sort(key=lambda p: p * rng.random())
            else:
                rng.shuffle(cand)
            P, s = [], 0.0
            for p in cand:
                if s + 1.0 / p <= 1.0:
                    P.append(p)
                    s += 1.0 / p
                if len(P) >= rng.choice([5, 12, 40, 200]):
                    break
            P = sorted(P)
        if len(P) >= 2:
            out.append((M, P))
    return out


def main():
    fam = sys.argv[1] if len(sys.argv) > 1 else "small"
    size = int(sys.argv[2]) if len(sys.argv) > 2 else 150
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rng = random.Random(seed)
    inst = make(fam, size, rng)
    n = bad_ident = bad2 = neither = 0
    thin = thin_fail = 0
    win = win_fail = 0
    worst_win = None
    neither_ex = []
    min_margin = None
    for M, P in inst:
        a = analyse(M, P)
        n += 1
        if a["ident"] != a["phi"]:
            bad_ident += 1
        bad2 += a["viol2"]
        thick = a["z2"] >= a["z0"]
        if not thick and a["Rstar"] < 0:
            neither += 1
            if len(neither_ex) < 8:
                neither_ex.append((M, P if len(P) <= 12 else (P[0], "...", P[-1], len(P)), a["z0"], a["z2"], a["Rstar"]))
        if not thick and a["F"] > 0:
            m = a["Rstar"]
            if min_margin is None or m < min_margin[0]:
                min_margin = (m, M, P if len(P) <= 12 else (P[0], "...", P[-1], len(P)), a["z0"], a["z2"], a["F"])
        lam = sum(1.0 / p for p in P)
        if lam <= 1.0 + 1e-12:
            thin += 1
            if (a["min_good"] is not None and a["min_good"] <= 0) or (a["min_bad"] is not None and a["min_bad"] < 0):
                thin_fail += 1
        # windows
        if fam != "small" or n % 37 == 0:
            for mode in ("rand", "centre", "spread"):
                Pw = P if len(P) <= 40 else P[:40]
                x = crt_window(M, Pw, rng, mode)
                dl = delta_window(M, x, P, a["F"])
                win += 1
                bound = max(a["Rstar"], a["z2"] - a["z0"])
                if dl < bound:
                    win_fail += 1
                    if worst_win is None or dl - bound < worst_win[0]:
                        worst_win = (dl - bound, M, x, P if len(P) <= 12 else (P[0], "...", P[-1], len(P)), dl, a["Rstar"], a["z2"] - a["z0"])
    print("family %s: %d instances" % (fam, n))
    print("  (1) identity failures: %d      (2) Ssub bound / bad-pair failures: %d" % (bad_ident, bad2))
    print("  (3) windows tested: %d ; Delta < max(Rstar, z2-z0) in %d   %s" % (win, win_fail, worst_win if worst_win else ""))
    print("  (4) instances with sum 1/p <= 1: %d ; with a non-positive good pair or negative bad pair: %d" % (thin, thin_fail))
    print("  (5) neither thick nor Rstar >= 0: %d   smallest Rstar among non-thick instances with F > 0: %s" % (neither, min_margin))
    for e in neither_ex:
        print("      NEITHER:", e)


if __name__ == "__main__":
    main()
