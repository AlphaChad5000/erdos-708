# Referee 14 numerical checks, written from the definitions in paper_under_review.md.
import random, math, sys
from math import prod

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[:2] = b"\0\0"
    for i in range(2, int(n**0.5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]

PR = primes_upto(20000)

def smooth_part(u, Q):          # p-smooth part: Q = primes below p
    m = 1
    for q in Q:
        while u % q == 0:
            u //= q; m *= q
    return m, u                 # (m_p(u), rough cofactor)

_src_cache = {}
def _sources(p, L):
    key = (p, L)
    if key not in _src_cache:
        import bisect
        Q = [q for q in PR if q < p]
        C = {}; smooth_upto = []
        for u in range(1, L + 1):
            m, t = smooth_part(u, Q)
            if t == 1: smooth_upto.append(u)
            else: C[m] = C.get(m, 0) + 1
        Psi = lambda y: bisect.bisect_right(smooth_upto, y)
        b1 = sum(Psi(L // m) - 1 for m in smooth_upto if m * p <= L)
        def d(N):
            c = 0
            for a in range(1, int(N**0.5) + 1):
                if N % a == 0: c += 1 if a * a == N else 2
            return c
        b2 = sum(d(N) for N in smooth_upto)
        assert b2 <= len(smooth_upto) * max(d(N) for N in range(1, L + 1))
        psis = {m: Psi(L // m) for m in C}
        if len(_src_cache) > 50: _src_cache.clear()
        _src_cache[key] = (C, psis, b1, b2)
    return _src_cache[key]

def exact_host_stats(p, L, x):
    """J = {x+1..x+L}. Returns (left_out_total, bound1, bound2, per_m_ok, per_m_ok_strong)."""
    Q = [q for q in PR if q < p]
    C, psis, b1, b2 = _sources(p, L)
    H = {}
    for b in range(x + 1, x + L + 1):
        m, t = smooth_part(b, Q)
        H[m] = H.get(m, 0) + 1   # elements of J with smooth part exactly m
    left = 0; ok = True; ok_strong = True
    for m, c in C.items():
        lo = max(0, c - H.get(m, 0))
        left += lo
        assert L // m >= p
        if lo > psis[m] - 1: ok = False
        if lo > max(0, psis[m] - 2): ok_strong = False
    return left, b1, b2, ok, ok_strong

def crt_adversary(p, L, rng):
    """x such that x+1+r_q is divisible by q for many small primes at chosen offsets (many J elements hit by primes < p)."""
    Q = [q for q in PR if q < p]
    x = 0; mod = 1
    for q in Q:
        r = rng.randrange(q)                 # want x ≡ r mod q
        # solve x ≡ cur (mod), x ≡ r (q)
        t = ((r - x) * pow(mod, -1, q)) % q
        x += mod * t; mod *= q
    return x + mod * rng.randrange(1, 5)

def adversarial_positions(p, L, rng):
    Q = [q for q in PR if q < p]
    P = prod(Q) if Q else 1
    out = [0, 1, 2, L, L + 1, 2 * L, P, P - 1, P + 1, max(0, P - L), max(0, P - L - 1), max(0, P - L // 2),
           2 * P - L // 2, P * P, P * P - L // 2, math.factorial(min(L, 25)), math.factorial(min(L, 25)) - L // 2 if math.factorial(min(L,25)) > L else 0]
    for q in Q[-3:]:
        out += [q ** 5, max(0, q ** 5 - L // 2)]
    out += [crt_adversary(p, L, rng) for _ in range(6)]
    # windows avoiding small p-smooth hosts: start just above L# style numbers
    lc = 1
    for a in range(2, min(L, 40) + 1): lc = lc * a // math.gcd(lc, a)
    out += [lc, lc + 1, max(0, lc - L - 1), max(0, lc - L // 2), 3 * lc + 1]
    return [max(0, v) for v in out]

def test_C(seed=1):
    rng = random.Random(seed)
    n = 0; worst = (0, None); bad = []; strong_fail = 0; maxratio = 0
    primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 61, 71, 83, 97, 127, 199]
    for p in primes:
        Ls = sorted(set([1, 2, p - 1, p, p + 1, 2 * p - 1, 2 * p, 2 * p + 1, 3 * p, p * p - 1, p * p, p * p + 1, 2 * p * p, p ** 3 if p <= 13 else 5 * p * p]
                        + [rng.randrange(p, 40 * p) for _ in range(6)] + [rng.randrange(p, 2000) for _ in range(4)] + list(range(p, min(3 * p, 60)))))
        for L in Ls:
            if L < 1 or L > 2600: continue
            xs = adversarial_positions(p, L, rng) + [rng.randrange(0, 10 * L + 5) for _ in range(6)] + [rng.randrange(10**6, 10**12) for _ in range(4)] + [rng.randrange(10**30, 10**40)]
            for x in xs:
                left, b1, b2, ok, oks = exact_host_stats(p, L, x)
                n += 1
                if not ok or left > b1 or b1 > b2: bad.append((p, L, x, left, b1, b2, ok))
                if not oks: strong_fail += 1
                if left > worst[0]: worst = (left, (p, L, x, b1, b2))
                if b1 > 0: maxratio = max(maxratio, left / b1)
    print("PROP C: cases", n, "violations", len(bad), "strong(Psi-2) per-m failures", strong_fail)
    print("  worst left-out:", worst, " max left/bound1:", round(maxratio, 4))
    for b in bad[:10]: print("  BAD", b)

def test_C_exhaustive():
    # all window positions x in [0, X) for small p, L (catches periodic worst cases for small primorials)
    n = 0; bad = 0; worst = {}
    for p in [3, 5, 7, 11, 13]:
        Q = [q for q in PR if q < p]; P = prod(Q)
        for L in list(range(p, 6 * p + 1)) + [p * p, p * p + p, 3 * p * p]:
            X = min(P * 3, 2500)
            for x in range(0, X):
                left, b1, b2, ok, oks = exact_host_stats(p, L, x)
                n += 1
                if not ok or left > b1: bad += 1; print("  BAD", p, L, x, left, b1)
                k = (p, L)
                if left > worst.get(k, (-1,))[0]: worst[k] = (left, x, b1)
    print("PROP C exhaustive small: cases", n, "violations", bad)
    top = sorted(worst.items(), key=lambda kv: -kv[1][0] / max(1, kv[1][2]))[:8]
    for k, v in top: print("   (p,L)=", k, " max left-out", v[0], "at x=", v[1], "bound1", v[2])

# ---------------- Proposition B -----------------
def ell(s, z): return max(s + z - 1, 0.0) - max(s - 1, 0.0)

def test_B(trials=250, seed=2):
    rng = random.Random(seed)
    viol = 0; stepviol = 0; minslack = 1e9; minstep = 1e9; nsteps = 0; maxdefect = 0; Dviol = 0
    for tr in range(trials):
        M = rng.choice([rng.randrange(1, 60), rng.randrange(60, 400), rng.randrange(400, 900)])
        mode = rng.randrange(5)
        x = [0, rng.randrange(0, 3 * M + 3), rng.randrange(10**5, 10**9), None, rng.randrange(10**15, 10**20)][mode]
        if x is None:
            x = crt_adversary(rng.choice([7, 11, 13, 17, 23]), M, rng)
        prs = [q for q in PR if q <= x + M] if x + M < 20000 else PR[:]
        zmode = rng.randrange(4)
        z = {}
        for q in PR:
            if q > max(M, 50) * 3: break
            if zmode == 0: z[q] = rng.random()
            elif zmode == 1: z[q] = rng.choice([0.0, 1.0, rng.random()])
            elif zmode == 2: z[q] = 1.0 if q < 30 else rng.random() * 0.3
            else: z[q] = rng.choice([0.0, 0.5, 1.0])
        zp = [(q, v) for q, v in z.items() if v > 0]
        def fact_w(n):            # list of (q, e) restricted to primes with weights; other primes have z=0
            w = 0.0
            for q, v in zp:
                if q > n: break
                while n % q == 0: n //= q; w += v
            return w
        I = list(range(x + 1, x + M + 1))
        def wfull(n):
            w = 0.0
            for q, v in zp:
                while n % q == 0: n //= q; w += v
            return w
        lhs = sum(max(wfull(b) - 1, 0.0) for b in I)
        rhs = sum(max(wfull(k) - 2, 0.0) for k in range(1, M + 1))
        defect = 0.0
        dmax = 0
        for N in range(1, M + 1):
            c = sum(1 for a in range(1, N + 1) if N % a == 0) if M <= 60 else 0
            dmax = max(dmax, c)
        for p, zv in zp:
            if p > M: break
            Q = [q for q in PR if q < p]
            def wlt(n):
                w = 0.0
                for q in Q:
                    v = z.get(q, 0.0)
                    while n % q == 0: n //= q; w += v
                return w
            j = 1
            while p ** j <= M:
                L = M // p ** j
                Ipj = [b // p ** j for b in I if b % p ** j == 0]
                assert len(Ipj) >= L and all(Ipj[i + 1] == Ipj[i] + 1 for i in range(len(Ipj) - 1)) and Ipj[0] >= 1
                off = rng.randrange(len(Ipj) - L + 1)
                J = Ipj[off:off + L]
                # exact-host partial matching (Prop C): group by smooth part
                src = {}
                for u in range(1, L + 1):
                    m, t = smooth_part(u, Q)
                    if t > 1: src.setdefault(m, []).append(u)
                host = {}
                for c in J:
                    m, t = smooth_part(c, Q)
                    host.setdefault(m, []).append(c)
                delta = 0; matched = []
                for m, us in src.items():
                    hs = host.get(m, [])
                    rng.shuffle(us)
                    k = min(len(us), len(hs))
                    matched += list(zip(us[:k], hs[:k]))
                    delta += len(us) - k
                # verify hypotheses of Prop B for this matching
                assert len(set(h for _, h in matched)) == len(matched)
                for u, h in matched:
                    assert h % smooth_part(u, Q)[0] == 0
                f = lambda s: ell(s + (j - 1) * zv, zv)
                left_side = sum(f(wlt(c)) for c in Ipj)
                right_side = sum(f(wlt(u)) for us in src.values() for u in us)
                slack = left_side - (right_side - zv * delta)
                nsteps += 1
                minstep = min(minstep, slack)
                if slack < -1e-9: stepviol += 1
                defect += zv * delta
                maxdefect = max(maxdefect, delta)
                j += 1
        s = lhs - (rhs - defect)
        minslack = min(minslack, s)
        if s < -1e-9: viol += 1; print("  B VIOLATION", M, x, lhs, rhs, defect)
    print("PROP B: trials", trials, "violations", viol, "min slack", round(minslack, 6),
          "| per-(p,j) step checks", nsteps, "violations", stepviol, "min step slack", round(minstep, 6), "| max delta", maxdefect)

def test_step_identity(trials=150, seed=3):
    # Theorem G steps 1,2,4 as used in Prop B: sum_{(p,j)} sum_{u in S_p(L)} f = sum_{2<=k<=M} (w(k) - z_{P+(k)} - 1)^+ >= sum (w(k)-2)^+
    rng = random.Random(seed); bad = 0
    for tr in range(trials):
        M = rng.randrange(1, 500)
        z = {q: rng.choice([0.0, 1.0, rng.random()]) for q in PR if q <= M}
        def fac(n):
            out = []
            for q in PR:
                if q * q > n: break
                while n % q == 0: out.append(q); n //= q
            if n > 1: out.append(n)
            return out
        tot = 0.0
        for p in z:
            j = 1
            while p ** j <= M:
                L = M // p ** j
                for u in range(1, L + 1):
                    fu = fac(u)
                    if fu and max(fu) >= p:
                        s = sum(z[q] for q in fu if q < p)
                        tot += ell(s + (j - 1) * z[p], z[p])
                j += 1
        ref = 0.0; ref2 = 0.0
        for k in range(2, M + 1):
            fk = fac(k); w = sum(z[q] for q in fk)
            ref += max(w - z[max(fk)] - 1, 0.0); ref2 += max(w - 2, 0.0)
        if abs(tot - ref) > 1e-7 or ref < ref2 - 1e-9: bad += 1
    print("Step 1/2/4 identity (sum over S_p(L) = sum (w - z_P+ - 1)^+ >= sum (w-2)^+): trials", trials, "failures", bad)

def test_D(seed=4):
    # Corollary D: delta_{p,j} <= Psi_p(M) d_max(M); number of pairs <= pi(P0) log2 M; Psi_p(M) <= Psi(M, P0)
    rng = random.Random(seed); bad = 0; n = 0; worst = 0
    for tr in range(60):
        M = rng.randrange(2, 3000); P0 = rng.choice([2, 3, 5, 7, 10, 13, 20, 30])
        x = rng.choice([0, rng.randrange(0, 5 * M), crt_adversary(13, M, rng)])
        dm = [0] * (M + 1)
        for a in range(1, M + 1):
            for b in range(a, M + 1, a): dm[b] += 1
        dmax = max(dm[1:])
        Qall = [q for q in PR if q <= P0]
        PsiP0 = sum(1 for u in range(1, M + 1) if smooth_part(u, Qall)[1] == 1)
        total = 0; pairs = 0
        for p in Qall:
            Q = [q for q in PR if q < p]
            Psip = sum(1 for u in range(1, M + 1) if smooth_part(u, Q)[1] == 1)
            assert Psip <= PsiP0
            j = 1
            while p ** j <= M:
                L = M // p ** j
                # J = first L elements of I/p^j
                first = ((x + 1 + p ** j - 1) // p ** j)
                left, b1, b2, ok, oks = exact_host_stats(p, L, first - 1)
                n += 1; pairs += 1
                if left > Psip * dmax: bad += 1
                total += left
                j += 1
        E = len(Qall) * math.log2(M) * PsiP0 * dmax
        if total > E or pairs > len(Qall) * math.log2(M) + 1e-9: bad += 1
        if E > 0: worst = max(worst, total / E)
    print("COR D: (p,j) pairs", n, "violations", bad, "max total/E_small", round(worst, 5))

def asymptotics():
    # size of E_small relative to n at M = 8n^3, P0 = (log n)^A0: is it < n at accessible n?  (exact smooth count by recursion)
    from functools import lru_cache
    import sys
    sys.setrecursionlimit(10000)
    def Psi(x, ps):
        @lru_cache(maxsize=None)
        def rec(x, i):
            if x < 1: return 0
            if i == 0: return 1
            if x < ps[0]: return 1
            if i == 1: return x.bit_length() if ps[0] == 2 else int(math.log(x, ps[0]) + 1e-12) + 1
            tot = 0; q = ps[i - 1]; y = x
            while y >= 1:
                tot += rec(y, i - 1); y //= q
            return tot
        return rec(x, len(ps))
    for A0 in (1.2, 1.4):
        for e in (6, 10, 20, 40, 80):
            n = 10 ** e; M = 8 * n ** 3; P0 = math.log(n) ** A0
            ps = [q for q in PR if q <= P0]
            ps = tuple(ps)
            if len(ps) > 60: print("  A0", A0, "n=1e%d" % e, "skipped (too many primes)"); continue
            ps2 = ps
            # exact Psi for primes <= P0 (with p=2 handled exactly)
            def Psi2(x, i):
                if x < 1: return 0
                if i == 0: return 1
                if i == 1: return x.bit_length()
                tot = 0; q = ps2[i - 1]; y = x
                while y >= 1:
                    tot += Psi2c(y, i - 1); y //= q
                return tot
            Psi2c = lru_cache(maxsize=None)(Psi2)
            val = Psi2c(M, len(ps2))
            print("  A0=%.1f n=1e%d: P0=%.1f pi(P0)=%d  log Psi(8n^3,P0)/log n = %.3f  (limit exponent 3(1-1/A0)=%.3f);  pi(P0)*log2(M)*Psi vs n: 10^%.1f vs 10^%d"
                  % (A0, e, P0, len(ps2), math.log(val) / math.log(n), 3 * (1 - 1 / A0), math.log10(len(ps2) * math.log2(M) * val), e))

if __name__ == "__main__":
    test_C()
    test_C_exhaustive()
    test_step_identity()
    test_B()
    test_D()
    asymptotics()
