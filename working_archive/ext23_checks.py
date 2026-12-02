"""Checks for the extension of Theorem S to n <= 23 (Section 7.5 of the note).

Standard library only.

(1) Counting fact with six primes 2..13: s_i(L) <= m_i(L) for all L except L = 13 at levels 3,4,5.
(2) Small facts: m_30(13), m_210(13), m_2310(13); 10 consecutive integers contain one coprime to 210.
(3) Two-progression lemma: two different progressions A(d), A(d') with >= 13 terms each have a
    union of at least 24 elements (brute force over d, d', M, x).
(4) Facet counts used in Step 5 (multiples of 17 and 19) and Step 6 (the one multiple of 13).
(5) The conditional lemma Sm': run the six-prime construction on random 13-smooth sets; whenever
    the hypothesis on critical c holds the construction must succeed, and its output is verified
    exactly (injective, k ~ mu(k), (k/P+(k)) | mu(k)).
"""
import sys, math, random
from itertools import combinations

P6 = [2, 3, 5, 7, 11, 13]


def m_table(Q):
    cop = [1 if math.gcd(i, Q) == 1 else 0 for i in range(2 * Q)]
    pre = [0]
    for c in cop:
        pre.append(pre[-1] + c)
    return [0] + [min(pre[s + r] - pre[s] for s in range(Q)) for r in range(1, Q + 1)]


def smooth_numbers(primes, bound):
    out = [1]
    for p in primes:
        new = []
        for v in out:
            w = v
            while w <= bound:
                new.append(w)
                w *= p
        out = new
    return sorted(v for v in out if v >= 2)


def check_counting(bound):
    print("== (1) counting fact, primes 2..13, smooth L <= 2^%d ==" % int(math.log2(bound)))
    allfail = []
    for i in range(6):
        Q = math.prod(P6[:i])
        if Q == 1:
            mfun = lambda L: L
        else:
            tab = m_table(Q)
            phi = tab[Q]
            mfun = lambda L, tab=tab, phi=phi, Q=Q: phi * (L // Q) + tab[L % Q]
        sm = smooth_numbers(P6[i:], bound)
        fails = []
        for idx, k in enumerate(sm):
            nxt = sm[idx + 1] if idx + 1 < len(sm) else None
            if idx + 1 > mfun(k):
                # s is constant on [k, nxt); m is non-decreasing: record every failing L in between
                L = k
                while (nxt is None or L < nxt) and idx + 1 > mfun(L):
                    fails.append((L, idx + 1, mfun(L)))
                    L += 1
        print(f"  level {i} (Q={Q}): {len(sm)} smooth values checked; failures (L, s, m): {fails}")
        allfail += [(i,) + f for f in fails]
    return allfail


def small_facts():
    print("== (2) small facts ==")
    for Q in (30, 210, 2310):
        t = m_table(Q)
        print(f"  m_{Q}(13) = {t[13]},  m_{Q}(14) = {t[14]},  m_{Q}(17) = {t[17]},  m_{Q}(19) = {t[19]}")
    t = m_table(210)
    print("  least L with m_210(L) >= 1:", next(L for L in range(1, 211) if t[L] >= 1))
    t = m_table(30)
    print("  least L with m_30(L) >= 1:", next(L for L in range(1, 31) if t[L] >= 1))


def two_progressions(dmax=45):
    print("== (3) two-progression lemma ==")
    worst = None
    cases = 0
    for d in range(1, dmax + 1):
        for d2 in range(d + 1, dmax + 1):
            l = d * d2 // math.gcd(d, d2)
            # A(d2) can have >= 13 terms only if M > 12 d2; for M >= 24 d2 it alone has >= 24 terms
            for M in range(12 * d2 + 1, 24 * d2):
                if M // d >= 24:
                    continue                                  # A(d) alone has >= 24 terms
                for x in range(l):
                    a = (x + M) // d - x // d
                    b = (x + M) // d2 - x // d2
                    if a >= 13 and b >= 13:
                        cases += 1
                        u = a + b - ((x + M) // l - x // l)
                        if worst is None or u < worst[0]:
                            worst = (u, d, d2, M, x, a, b)
    print(f"  cases with both >= 13 terms: {cases}; minimum union: {worst}")
    return worst


def nonmult(n, p):
    """least number of non-multiples of p among n consecutive integers"""
    return n - -(-n // p)


def facet_counts():
    print("== (4) facet counts ==")
    for qs, epsmax in ((17, 5), (19, 3)):
        print(f"  q* = {qs}, epsilon <= {epsmax}:  (p, q~): n = floor(p q*/q~), forced non-lattice")
        for p in (2, 3, 5):
            row = []
            for qt in (2, 3, 5, 7, 11, 13):
                if qt == p or qt < p:
                    continue
                n = p * qs // qt
                row.append(f"q~={qt}: n={n}, e={nonmult(n, p)}{'  EXCLUDED' if nonmult(n, p) > epsmax else ''}")
            print(f"    p={p}: " + "; ".join(row))
        print(f"    own facets q* delta/p need p-1 <= {epsmax}: p <= {epsmax + 1}")
    print("  one multiple of 13 (N = 13, M < 14 delta):")
    print("    P+(delta)=11: facet 13delta/11 has >=", 11 * 13 // 13, "multiples, forced non-lattice:", nonmult(11, 11))
    print("    P+(delta)=7: facet 11delta/7 has >=", 7 * 13 // 11, "multiples, non-lattice >=", nonmult(8, 7),
          "; facet 13delta/7 has >=", 7 * 13 // 13, ", non-lattice >=", nonmult(7, 7))
    # brute force of the same numbers over actual windows (unit u = delta/p, window of real length in [qs*p, 23p))
    def brute(p, qt, qs, top):
        best = None
        for Lam in range(qs * p, top * p):          # number of integers m with m*u in I is Lam or Lam+1; take Lam
            for s in range(p * qt):
                cnt = sum(1 for m in range(s, s + Lam) if m % qt == 0 and m % p != 0)
                if best is None or cnt < best:
                    best = cnt
        return best
    ok = True
    for qs, top in ((17, 23), (19, 23), (13, 14)):
        for p in (2, 3, 5, 7, 11):
            for qt in (3, 5, 7, 11, 13):
                if qt <= p:
                    continue
                n = p * qs // qt
                if brute(p, qt, qs, top) < nonmult(n, p):
                    ok = False
                    print("    MISMATCH", p, qt, qs)
    print("    brute force over windows agrees with the lower bounds n - ceil(n/p):", ok)


# ---------- the six-prime construction (Lemma Sm') ----------
def factor13(n):
    out = []
    m = n
    for p in P6:
        while m % p == 0:
            out.append(p)
            m //= p
    assert m == 1
    return out


class Fail(Exception):
    pass


def build(X, lo, n, level):
    X = sorted(X)
    if not X:
        return {}
    Q = math.prod(P6[:level])
    p = P6[level]
    mu = {}
    prim = [k for k in X if k in P6]
    Xp = [k for k in X if k % p == 0 and k != p]
    rest = [k for k in X if k % p != 0 and k not in P6]
    if Xp:
        first = (lo + p - 1) // p
        last = (lo + n - 1) // p
        sub = build([k // p for k in Xp], first, last - first + 1, level)
        for k in Xp:
            mu[k] = p * sub[k // p]
    if rest:
        mu.update(build(rest, lo, n, level + 1))
    used = set(mu.values())
    free = [b for b in range(lo, lo + n) if math.gcd(b, Q) == 1 and b not in used]
    if len(free) < len(prim):
        raise Fail()
    for k, b in zip(prim, free):
        mu[k] = b
    return mu


def hypothesis_holds(X, lo, n):
    Xs = set(X)
    for k in X:
        if k % 13:
            continue
        c = k // 13
        if c == 1:
            continue
        r = factor13(c)[-1]
        if r not in (7, 11, 13):
            continue
        mult = [b for b in range(lo, lo + n) if b % c == 0]
        if len(mult) != 13:
            continue
        Qr = math.prod(q for q in P6 if q < r)
        hosts = sum(1 for b in mult if math.gcd(b // c, Qr) == 1)
        dem = sum(1 for q in P6 if r <= q <= 13 and q * c in Xs)
        if dem > hosts:
            return False
    return True


def crt(conds):
    x, m = 0, 1
    for r, q in conds:
        g = math.gcd(m, q)
        assert (r - x) % g == 0
        x = (x + m * (((r - x) // g * pow(m // g, -1, q // g)) % (q // g))) % (m * q // g)
        m = m * q // g
    return x, m


def test_lemma(trials, seed=5):
    print("== (5) conditional lemma Sm' ==")
    rng = random.Random(seed)
    stats = dict(hyp_true=0, hyp_false=0, built=0, fail_with_hyp=0, fail_without_hyp=0)
    for _ in range(trials):
        M = rng.choice([rng.randrange(13, 200), rng.randrange(200, 3000), rng.randrange(3000, 60000)])
        full = smooth_numbers(P6, M)
        X = full if rng.random() < 0.5 else rng.sample(full, rng.randrange(1, len(full) + 1))
        mode = rng.random()
        if mode < 0.25:
            x = rng.randrange(10 ** 6)
        elif mode < 0.5:
            pos = rng.randrange(1, M + 1)
            conds = []
            for p in P6:
                q = p
                while q <= M * M:
                    q *= p
                conds.append(((-pos) % q, q))
            x = crt(conds)[0]
        else:
            # make some 13c in X critical: choose c with exactly 13 multiples and cofactors in the block 114..126
            cands = [k // 13 for k in X if k % 13 == 0 and k > 13 and 14 * (k // 13) > max(X)]
            if not cands:
                x = rng.randrange(10 ** 6)
            else:
                c = rng.choice(cands)
                j0 = 2310 * rng.randrange(1, 10 ** 5) + rng.choice([114, 2184, -6, 24, 84, 0, 200])
                Mx = max(X)
                lo_x1 = c * (j0 - 1) + 1
                hi_x1 = min(c * j0, c * (j0 + 13) - Mx)
                x = (rng.randrange(lo_x1, hi_x1 + 1) - 1) if hi_x1 >= lo_x1 else rng.randrange(10 ** 6)
        Mx = max(X)
        hyp = hypothesis_holds(X, x + 1, Mx)
        try:
            mu = build(X, x + 1, Mx, 0)
            assert len(set(mu.values())) == len(X) == len(mu)
            for k in X:
                b = mu[k]
                assert x + 1 <= b <= x + Mx
                f = factor13(k)
                assert b % (k // f[-1]) == 0
            stats["built"] += 1
            ok = True
        except Fail:
            ok = False
        if hyp:
            stats["hyp_true"] += 1
            if not ok:
                stats["fail_with_hyp"] += 1
        else:
            stats["hyp_false"] += 1
            if not ok:
                stats["fail_without_hyp"] += 1
    print("  ", stats)
    return stats


def min_odd_hits(primes, lam_lo, lam_hi):
    """min over windows of lam consecutive integers (lam_lo <= lam <= lam_hi) of the number of odd m
    in the window divisible by at least one of `primes`; also returns the number of even m there."""
    from itertools import accumulate
    period = 2 * math.prod(primes)
    ind = [1 if (m % 2 == 1 and any(m % q == 0 for q in primes)) else 0 for m in range(period + lam_hi + 1)]
    pre = [0] + list(accumulate(ind))
    out = {}
    for lam in range(lam_lo, lam_hi + 1):
        out[lam] = min(pre[s + lam] - pre[s] for s in range(period))
    return out


def step5_minima():
    print("== (6) Step 5 with delta a power of 2: forced elements of E (unit delta/2) ==")
    # h <= 23.  q* = 17: T' = {2,3,5,7,11,13}; window has >= 34 integers and at most 22 even ones
    r = min_odd_hits([3, 5, 7, 11, 13, 17], 34, 45)
    print("  q*=17, odd multiples of 3,5,7,11,13,17:", r, " (must exceed epsilon <= 6)")
    # q* = 19, S' = {17,19}: T' = {2,5,7,11,13}; window has >= 38 integers
    r = min_odd_hits([5, 7, 11, 13, 17, 19], 38, 45)
    print("  q*=19, odd multiples of 5,7,11,13,17,19:", r, " (must exceed epsilon <= 4)")
    r = min_odd_hits([5, 7], 38, 45)
    print("  q*=19, odd multiples of 5,7 only:", r)
    r = min_odd_hits([3, 5], 34, 45)
    print("  q*=17, odd multiples of 3,5 only:", r)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("all", "1"):
        fails = check_counting(2 ** 40)
        print("  all failures (level, L, s, m):", fails)
    if what in ("all", "2"):
        small_facts()
    if what in ("all", "3"):
        two_progressions()
    if what in ("all", "4"):
        facet_counts()
    if what in ("all", "5"):
        test_lemma(int(sys.argv[2]) if len(sys.argv) > 2 else 4000)
    if what in ("all", "6"):
        step5_minima()
