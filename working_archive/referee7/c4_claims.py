# Intermediate claims in the proof of Theorem S'' that use only "h = |N(X)| <= 23"
# (not the violator property), attacked directly on small sets X with small neighbourhood.
import sys
import math
import random
import time
from engine import prog_mask, nbr_mask, window_graph, prime_factors

P13 = [2, 3, 5, 7, 11, 13]


def smooth_list(P, lim):
    out = []
    for n in range(1, lim + 1):
        m = n
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23):
            if p > P:
                break
            while m % p == 0:
                m //= p
        if m == 1:
            out.append(n)
    return out


def is_smooth(n, P):
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        if p > P:
            break
        while n % p == 0:
            n //= p
    return n == 1


def pick_window(rnd, delta, N, jres=None, jmod=1):
    """window with exactly N multiples of delta, N*delta <= M < (N+1)*delta"""
    r = rnd.random()
    if r < 0.15:
        M = N * delta
    elif r < 0.3:
        M = (N + 1) * delta - 1
    else:
        M = rnd.randint(N * delta, (N + 1) * delta - 1)
    lo = M - N * delta
    r = rnd.random()
    s = lo if r < 0.15 else (delta - 1 if r < 0.3 else rnd.randint(lo, delta - 1))
    if jres and rnd.random() < 0.7:
        j1 = rnd.choice(jres) + jmod * rnd.randint(0, 10 ** rnd.randint(0, 6))
    else:
        j1 = rnd.randint(1, 10 ** rnd.randint(1, 9))
    if j1 == 0:
        j1 = jmod
    x = j1 * delta - s - 1
    return M, x, j1


def T3(budget, seed):
    """Step 3: if N(k) subset L = A(delta) then k in {2 delta, ..., N delta}"""
    rnd = random.Random(seed)
    t0 = time.time()
    n = 0
    nonempty = 0
    maxcl = 0
    while time.time() - t0 < budget:
        M = rnd.randint(26, 900)
        x = rnd.choice([rnd.randint(0, 10 ** 12), rnd.randint(0, 200)])
        ks, nb = window_graph(M, x)
        for delta in range(M // 24 + 1, M // 12 + 2):
            L = prog_mask(M, x, delta)
            N = L.bit_count()
            if not (2 <= N <= 23):
                continue
            n += 1
            cl = [k for k, m in zip(ks, nb) if m & ~L == 0]
            for k in cl:
                assert k % delta == 0 and 2 <= k // delta <= N, (M, x, delta, k)
            assert len(cl) <= N - 1
            if cl:
                nonempty += 1
                maxcl = max(maxcl, len(cl) - (N - 1))
    print("T3 (Step 3 rigidity): (window,delta) cases %d, with non-empty closure %d, max(|closure|-(N-1)) = %d: no failure" % (n, nonempty, maxcl))


def T4(budget, seed):
    """Step 4 (Case A): pair claims and the eps=10 count"""
    rnd = random.Random(seed)
    t0 = time.time()
    s11 = smooth_list(11, 40)
    cfg = []
    for r in (13, 17, 19):
        for D in s11:
            if D <= 16:
                cfg.append((r, D, 1))
    cfg.append((13, 1, 2))
    cfg.append((13, 2, 2))
    st = dict(windows=0, k0_small=0, pairs=0, pairs_adj_f0=0, eps10_windows=0, maxY=0, pair_eps10=0)
    maxY_ex = None
    adj_examples = []
    while time.time() - t0 < budget:
        r, D, g = rnd.choice(cfg)
        delta = D * r ** g
        k0 = r * delta
        N = rnd.choice([r, r, r, rnd.randint(r, 22)])
        M, x, j1 = pick_window(rnd, delta, N)
        if rnd.random() < 0.3:
            # align the window start with a multiple of a candidate d1 as well
            x = x + delta * rnd.randint(0, 5000)
        st['windows'] += 1
        L = prog_mask(M, x, delta)
        assert L.bit_count() == N
        H0 = nbr_mask(M, x, k0)
        ks, nb = window_graph(M, x)
        J = [(x + 1 + i) // delta for i in range(M) if (L >> i) & 1]
        f0s = [j for j in J if math.gcd(j, 210) == 1]
        assert f0s, "no j0 coprime to 210"
        f0bits = [1 << (delta * j - x - 1) for j in f0s]
        if H0.bit_count() <= 23:
            st['k0_small'] += 1
            for y, m in zip(ks, nb):
                if y == k0 or not is_smooth(y, 11):
                    continue
                H = H0 | m
                h = H.bit_count()
                if h > 23:
                    continue
                st['pairs'] += 1
                epsp = h - N
                if epsp == 10:
                    st['pair_eps10'] += 1
                for p in prime_factors(y):
                    d = y // p
                    Ad = prog_mask(M, x, d)
                    assert (Ad & L).bit_count() <= 1, ("|A(d) cap L| > 1", M, x, delta, y, d)
                    assert Ad.bit_count() <= epsp + 1, ("|A(d)| > eps+1", M, x, delta, y, d)
                    assert 12 * d > M
                for fb in f0bits:
                    if m & fb:
                        st['pairs_adj_f0'] += 1
                        if len(adj_examples) < 5:
                            adj_examples.append((M, x, delta, y, h, N))
                        assert y % 11 == 0, ("claim: 11 | y fails", M, x, delta, y)
                        assert epsp == 10, ("claim: eps = 10 fails", M, x, delta, y, epsp)
                        assert (H & ~L) & ~prog_mask(M, x, y // 11) == 0, ("claim: E in A(y/11) fails", M, x, delta, y)
        # eps = 10 count: N = 13, d1 with exactly 11 multiples, one of them in L, 11 d1 <= M
        if N == 13:
            for d1 in range(M // 12 + 1, M // 11 + 1):
                A1 = prog_mask(M, x, d1)
                if A1.bit_count() != 11 or (A1 & L).bit_count() != 1:
                    continue
                H = L | A1
                assert H.bit_count() == 23
                st['eps10_windows'] += 1
                Y = [y for y, m in zip(ks, nb) if m & ~H == 0 and is_smooth(y, 11)]
                if len(Y) > st['maxY']:
                    st['maxY'] = len(Y)
                    maxY_ex = (M, x, delta, d1, Y)
                assert len(Y) <= 13, ("eps=10 count exceeds 13", M, x, delta, d1, Y)
                # the whole closure (including k0 if it fits) must not be a violator
                X = [y for y, m in zip(ks, nb) if m & ~H == 0]
                assert len(X) <= 23
    print("T4 (Step 4):", st)
    print("   example pairs adjacent to an f0:", adj_examples)
    print("   largest Y in the eps=10 configuration:", maxY_ex)


def T5(budget, seed):
    """Step 5: (5a), (5c) and the forced neighbourhood sizes"""
    rnd = random.Random(seed)
    t0 = time.time()
    s11 = [d for d in smooth_list(11, 200) if d >= 2]
    st = dict(windows=0, a5_checked=0, c5_checked=0)
    minun = {}

    def e(p, pt, q):
        n = (p * q) // pt
        return n - -(-n // p)

    def note(key, val, info):
        if key not in minun or val < minun[key][0]:
            minun[key] = (val, info)

    while time.time() - t0 < budget:
        q = rnd.choice([17, 19])
        delta = rnd.choice(s11 if rnd.random() < 0.6 else [2, 4, 8, 16, 32, 3, 6, 12, 24, 9, 18, 5, 10, 15, 20, 7, 14, 21])
        N = rnd.randint(q, 23)
        M, x, j1 = pick_window(rnd, delta, N)
        if q * delta > M:
            continue
        st['windows'] += 1
        L = prog_mask(M, x, delta)
        ps = prime_factors(delta)
        Pd = ps[-1]
        H0 = nbr_mask(M, x, q * delta)
        h0 = H0.bit_count()
        if h0 <= 23:
            st['a5_checked'] += 1
            for p in ps:
                assert p - 1 <= h0 - N, ("(5a) fails", M, x, delta, q, p)
        # primes of delta too large -> neighbourhood >= 24
        lim = 7 if q == 17 else 5
        if Pd > lim:
            note(('N(q delta), P+(delta) > %d' % lim, q), h0, (M, x, delta))
            assert h0 >= 24, ("(5a) consequence fails", M, x, delta, q)
        for pt in [t for t in P13 if t >= Pd]:
            H1 = H0 | nbr_mask(M, x, pt * delta)
            h1 = H1.bit_count()
            if h1 <= 23:
                st['c5_checked'] += 1
                for p in ps:
                    if p != pt:
                        assert e(p, pt, q) <= h1 - N, ("(5c) fails", M, x, delta, q, p, pt)
        # forced sizes
        def un(*mult):
            H = H0
            for t in mult:
                H |= nbr_mask(M, x, t * delta)
            return H.bit_count()
        if Pd <= lim:
            if q == 17:
                if Pd == 7:
                    v = un(11); note(('17: 7|delta {17d,11d}',), v, (M, x, delta)); assert v >= 24
                elif Pd == 5:
                    v = un(7); note(('17: 5|delta {17d,7d}',), v, (M, x, delta)); assert v >= 24
                elif Pd == 3:
                    v = un(5, 7); note(('17: 3|delta {17d,5d,7d}',), v, (M, x, delta)); assert v >= 24
                else:
                    v = un(3, 5); note(('17: delta=2^a {17d,3d,5d}',), v, (M, x, delta)); assert v >= 24
            else:
                if Pd == 5:
                    for pt in (7, 11, 13):
                        v = un(pt); note(('19: 5|delta {19d,%dd}' % pt,), v, (M, x, delta)); assert v >= 24
                elif Pd == 3:
                    for pt in (5, 7):
                        v = un(pt); note(('19: 3|delta {19d,%dd}' % pt,), v, (M, x, delta)); assert v >= 24
                else:
                    v = un(3); note(('19: delta=2^a {19d,3d}',), v, (M, x, delta)); assert v >= 24
                    v = un(5, 7); note(('19: delta=2^a {19d,5d,7d}',), v, (M, x, delta)); assert v >= 24
    print("T5 (Step 5):", st)
    for k in sorted(minun, key=str):
        print("   min |N| for", k, "=", minun[k])


def T6(budget, seed):
    """Step 6: forced structures"""
    rnd = random.Random(seed)
    t0 = time.time()
    s7 = smooth_list(7, 40)
    s11 = smooth_list(11, 40)
    st = dict(r7=0, r11=0, r11_h23=0, r11_closure_max=0)
    min7 = None
    min11 = None
    cl_examples = []
    # exhaustive reduced versions first (scale invariance): r=7 with delta=7, r=11 with delta=11, all x in a full period
    for (delta, others, per, need) in ((7, (11, 13), 7 * 11 * 13, 24), (11, (13,), 11 * 13, 23)):
        mn = None
        cnt = 0
        for M in range(13 * delta, 14 * delta + 1):
            for x in range(per):
                if (x + M) // delta - x // delta != 13:
                    continue
                H = prog_mask(M, x, delta)
                for o in others:
                    H |= prog_mask(M, x, o)
                cnt += 1
                v = H.bit_count()
                if mn is None or v < mn:
                    mn = v
        print("T6 reduced exhaustive: windows of length %d..%d with exactly 13 multiples of %d: %d windows, min |A(%d) u %s| = %d (claimed >= %d)"
              % (13 * delta, 14 * delta, delta, cnt, delta, " u ".join("A(%d)" % o for o in others), mn, need))
        assert mn >= need
    while time.time() - t0 < budget:
        if rnd.random() < 0.5:
            u = rnd.choice([v for v in s7 if 7 * v <= 210])
            delta = 7 * u
            M, x, j1 = pick_window(rnd, delta, 13, [24], 30)
            st['r7'] += 1
            H = nbr_mask(M, x, 7 * delta) | nbr_mask(M, x, 11 * delta) | nbr_mask(M, x, 13 * delta)
            v = H.bit_count()
            if min7 is None or v < min7[0]:
                min7 = (v, M, x, delta)
            assert v >= 24, ("Step 6 r=7 fails", M, x, delta)
        else:
            u = rnd.choice([v for v in s11 if 11 * v <= 180])
            delta = 11 * u
            M, x, j1 = pick_window(rnd, delta, 13, [114, 84], 210)
            st['r11'] += 1
            H = nbr_mask(M, x, 11 * delta) | nbr_mask(M, x, 13 * delta)
            v = H.bit_count()
            if min11 is None or v < min11[0]:
                min11 = (v, M, x, delta)
            assert v >= 23, ("Step 6 r=11 fails", M, x, delta)
            if v == 23:
                st['r11_h23'] += 1
                ks, nb = window_graph(M, x)
                cl = [k for k, m in zip(ks, nb) if m & ~H == 0]
                for k in cl:
                    assert k in (121 * u, 128 * u, 143 * u), ("Step 6 r=11 closure fails", M, x, delta, cl)
                if len(cl) > st['r11_closure_max']:
                    st['r11_closure_max'] = len(cl)
                if len(cl_examples) < 4 and len(cl) == 3:
                    cl_examples.append((M, x, delta, cl))
    print("T6 (Step 6):", st, "min |N{7d,11d,13d}| =", min7, "min |N{11d,13d}| =", min11)
    print("   closures of size 3:", cl_examples)


if __name__ == "__main__":
    which = sys.argv[1]
    budget = float(sys.argv[2])
    seed = int(sys.argv[3])
    {'T3': T3, 'T4': T4, 'T5': T5, 'T6': T6}[which](budget, seed)
