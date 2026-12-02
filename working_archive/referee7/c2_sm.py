# Lemma Sm' (and Sm, Sm+): the construction of the proof implemented literally, verified exactly,
# plus exact maximum matchings to test the statement independently of the method.
import sys
import math
import random
import time
from engine import prog_mask, matching_deficiency, prime_factors

PR = [2, 3, 5, 7, 11, 13]
PRSET = set(PR)
Qs = [1, 2, 6, 30, 210, 2310, 30030]


def smooth_upto(primes, lim):
    res = [1]
    for p in primes:
        new = []
        for v in res:
            w = v
            while w <= lim:
                new.append(w)
                w *= p
        res = new
    return sorted(v for v in res if v >= 2)


def pplus(k):
    for p in reversed(PR):
        if k % p == 0:
            return p
    raise ValueError(k)


class Fail(Exception):
    pass


def check_H(X, lo, hi, i):
    """(H_i) of the proof, literally."""
    for k in X:
        if k % 13:
            continue
        c = k // 13
        if hi // c - (lo - 1) // c != 13:
            continue
        if c == 1:
            l = i
        else:
            l = PR.index(pplus(c))
        lhs = sum(1 for q in PR[l:] if q * c in X)
        j0 = (lo - 1) // c + 1
        rhs = sum(1 for j in range(j0, j0 + 13) if math.gcd(j, Qs[l]) == 1)
        if lhs > rhs:
            return False
    return True


def dagger_fails(X, lo, hi):
    """condition (dagger) of the statement of Lemma Sm', literally; returns list of violating critical c"""
    out = []
    for k in X:
        if k % 13:
            continue
        c = k // 13
        if c < 2:
            continue
        if hi // c - (lo - 1) // c != 13:
            continue
        r = pplus(c)
        if r < 7:
            continue
        lhs = sum(1 for q in PR if r <= q <= 13 and q * c in X)
        j0 = (lo - 1) // c + 1
        rhs = sum(1 for j in range(j0, j0 + 13) if all(j % t for t in PR if t < r))
        if lhs > rhs:
            out.append((c, r, lhs, rhs))
    return out


def construct(X, lo, hi, i, strict):
    """The construction in the proof of S_i'. X: set of integers >= 2 with prime factors in R_i,
    W = {lo..hi}. Returns dict k -> host. Raises Fail if the count for the primes fails.
    strict: assert the claims the proof makes on the way (window sizes, transfer of (H_i))."""
    if not X:
        return {}
    assert i < 6, X
    p = PR[i]
    X1 = [k for k in X if k % p == 0 and k != p]
    X3 = [k for k in X if k in PRSET]
    X2 = [k for k in X if k % p != 0 and k not in PRSET]
    assert len(X1) + len(X2) + len(X3) == len(X)
    if strict:
        assert hi - lo + 1 >= max(X)
        hi_ok = check_H(X, lo, hi, i)
    mu = {}
    if X1:
        lo1 = -(-lo // p)
        hi1 = hi // p
        Y = set(k // p for k in X1)
        if strict:
            assert hi1 - lo1 + 1 >= (hi - lo + 1) // p >= max(Y)
            assert max(Y) < max(X)
            if hi_ok:
                assert check_H(Y, lo1, hi1, i), ("H transfer X1 fails", sorted(X), lo, hi, i)
        nu = construct(Y, lo1, hi1, i, strict)
        for k in X1:
            mu[k] = p * nu[k // p]
    if X2:
        if strict and hi_ok:
            assert check_H(set(X2), lo, hi, i + 1), ("H transfer X2 fails", sorted(X), lo, hi, i)
        m2 = construct(set(X2), lo, hi, i + 1, strict)
        for k, b in m2.items():
            assert b % p != 0
            mu[k] = b
    if X3:
        used = set(mu.values())
        Q = Qs[i]
        need = len(X3)
        free = []
        b = lo
        while b <= hi and len(free) < need:
            if math.gcd(b, Q) == 1 and b not in used:
                free.append(b)
            b += 1
        if len(free) < need:
            raise Fail((i, lo, hi, sorted(X)))
        for k, b in zip(sorted(X3), free):
            mu[k] = b
    if strict:
        for k, b in mu.items():
            assert math.gcd(b, Qs[i]) == 1
    return mu


def verify(X, lo, hi, mu):
    assert set(mu.keys()) == set(X)
    vals = list(mu.values())
    assert len(set(vals)) == len(vals), "not injective"
    for k, b in mu.items():
        assert lo <= b <= hi
        assert b % (k // pplus(k)) == 0, ("P+ facet", k, b)
        q = k // math.gcd(k, b)
        assert q == 1 or q in PRSET, ("not adjacent", k, b)


def match_exists(X, lo, hi, mode):
    """exact: is there an injection X -> W with (k/P+(k)) | mu(k)  (mode 'plus')
    or with k ~ mu(k) (mode 'gamma')?"""
    M = hi - lo + 1
    x = lo - 1
    nb = []
    cache = {}
    for k in X:
        if mode == 'plus':
            ds = [k // pplus(k)]
        else:
            ds = [k // p for p in prime_factors(k)]
        m = 0
        for d in ds:
            if d not in cache:
                cache[d] = prog_mask(M, x, d)
            m |= cache[d]
        nb.append(m)
    return matching_deficiency(nb) == 0


def maximal_sets(Xfull, lo, hi):
    """all maximal subsets of Xfull satisfying (dagger) obtained by minimal removals"""
    fails = dagger_fails(Xfull, lo, hi)
    if not fails:
        return [set(Xfull)], fails
    import itertools
    options = []
    for (c, r, lhs, rhs) in fails:
        opts = [frozenset([13 * c])]
        others = [q * c for q in PR if r <= q < 13 and q * c in Xfull]
        need = lhs - rhs
        for comb in itertools.combinations(others, need):
            opts.append(frozenset(comb))
        options.append(opts)
    res = []
    for choice in itertools.product(*options):
        rem = set().union(*choice)
        X = set(Xfull) - rem
        if not dagger_fails(X, lo, hi):
            res.append(X)
    return res, fails


def special_blocks():
    """starts j1 mod Q of 13-blocks with the minimal number of integers coprime to Q (Q = 30, 210, 2310)"""
    out = {}
    for r, Q in ((7, 30), (11, 210), (13, 2310)):
        cnt = [sum(1 for j in range(j1, j1 + 13) if math.gcd(j, Q) == 1) for j1 in range(Q)]
        mn = min(cnt)
        out[r] = (Q, mn, [j1 for j1 in range(Q) if cnt[j1] == mn])
    return out


def suite_A(budget, seed):
    """maximal (dagger)-admissible subsets of ALL 13-smooth numbers <= |W|"""
    rnd = random.Random(seed)
    t0 = time.time()
    sb = special_blocks()
    print("special 13-blocks (r: Q, min count, starts):", {r: (v[0], v[1], v[2][:10], len(v[2])) for r, v in sb.items()})
    sm_all = smooth_upto(PR, 5000)
    stats = dict(windows=0, sets=0, dagger_fail_windows=0, construct_ok=0, full_fail_plus_nomatch=0, full_fail_gamma_nomatch=0,
                 full_fail_construct_fail=0)
    examples = []

    def do_window(lo, hi, strict):
        L = hi - lo + 1
        Xfull = [k for k in sm_all if k <= L]
        if not Xfull:
            return
        stats['windows'] += 1
        sets, fails = maximal_sets(Xfull, lo, hi)
        if fails:
            stats['dagger_fail_windows'] += 1
            # behaviour of the full set although (dagger) fails
            try:
                mu = construct(set(Xfull), lo, hi, 0, False)
                verify(Xfull, lo, hi, mu)
            except Fail:
                stats['full_fail_construct_fail'] += 1
            if not match_exists(Xfull, lo, hi, 'plus'):
                stats['full_fail_plus_nomatch'] += 1
                if len(examples) < 5:
                    examples.append(('no P+-matching for full set', lo, hi, fails))
                if not match_exists(Xfull, lo, hi, 'gamma'):
                    stats['full_fail_gamma_nomatch'] += 1
                    examples.append(('NO GAMMA MATCHING for full set', lo, hi, fails))
        for X in sets:
            stats['sets'] += 1
            assert check_H(X, lo, hi, 0) == (not dagger_fails(X, lo, hi))
            try:
                mu = construct(X, lo, hi, 0, strict)
            except Fail as e:
                print("CONSTRUCTION FAILED although (dagger) holds:", lo, hi, e.args, flush=True)
                raise
            verify(X, lo, hi, mu)
            stats['construct_ok'] += 1

    # (a) all small windows: L <= 120, x in [0, 2400)
    for L in range(2, 121):
        for x in range(0, 2400):
            do_window(x + 1, x + L, True)
    print("part (a) done: L<=120, x<2400; stats", stats, "t=%.0f" % (time.time() - t0), flush=True)
    # (b) engineered critical windows: c, |W| in [13c, 14c-1], exactly 13 multiples of c, all offsets,
    #     J over a full period of Q (or sampled), special blocks always included
    clist = [c for c in smooth_upto(PR, 400) if pplus(c) >= 7]
    full_cover = []
    for c in clist:
        r = pplus(c)
        Q, mn, starts = sb[r]
        nW = c * (c + 1) // 2
        if nW * Q <= 60000:
            full_cover.append(c)
            for L in range(13 * c, 14 * c):
                for s in range(L - 13 * c, c):
                    for j1 in range(1, Q + 1):
                        lo = j1 * c - s
                        if lo < 1:
                            continue
                        hi = lo + L - 1
                        assert hi // c - (lo - 1) // c == 13
                        do_window(lo, hi, False)
    print("part (b) done: full (L, offset, J mod Q) coverage for c in", full_cover, "; stats", stats, "t=%.0f" % (time.time() - t0), flush=True)
    # (c) sampled engineered windows for the remaining c, special blocks with prob 0.6, also |W| > max X not needed
    while time.time() - t0 < budget:
        c = rnd.choice(clist)
        r = pplus(c)
        Q, mn, starts = sb[r]
        L = rnd.randint(13 * c, 14 * c - 1)
        s = rnd.randint(L - 13 * c, c - 1)
        if rnd.random() < 0.6:
            j1 = rnd.choice(starts) + Q * rnd.randint(0, 10 ** rnd.randint(0, 6))
        else:
            j1 = rnd.randint(1, 10 ** 6)
        if j1 == 0:
            j1 = Q
        lo = j1 * c - s
        if lo < 1:
            continue
        do_window(lo, lo + L - 1, rnd.random() < 0.2)
    print("suite A final stats", stats, "t=%.0f" % (time.time() - t0))
    print("examples:", examples[:8])


def suite_B(budget, seed):
    """random subsets; windows possibly longer than max X"""
    rnd = random.Random(seed)
    t0 = time.time()
    sb = special_blocks()
    sm_all = smooth_upto(PR, 3000)
    st = dict(inst=0, dagger_ok=0, dagger_fail=0, fail_construct_ok=0, fail_plus_match=0, fail_gamma_match=0,
              fail_no_gamma=0, c1_cases=0, sm11=0)
    ex = []
    while time.time() - t0 < budget:
        mode = rnd.random()
        Lmax = rnd.choice([20, 40, 100, 100, 200, 200, 400, 800, 1500, 3000])
        pool = [k for k in sm_all if k <= Lmax]
        dens = rnd.choice([0.2, 0.5, 0.8, 0.95, 1.0])
        X = set(k for k in pool if rnd.random() < dens)
        if mode < 0.5 and Lmax >= 26:
            # force a critical configuration: pick c, make 13c the max region
            cs = [c for c in pool if 13 * c <= Lmax and pplus(c) >= 7] or [7]
            c = rnd.choice(cs)
            if 13 * c <= Lmax:
                X = set(k for k in X if k < 14 * c)
                X.add(13 * c)
                for q in PR:
                    if q >= pplus(c) and rnd.random() < 0.85:
                        X.add(q * c)
        elif mode < 0.6:
            # |W| = 13 with 13 in X (case c = 1)
            X = set(k for k in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13) if rnd.random() < 0.8)
            X.add(13)
            st['c1_cases'] += 1
        if not X:
            continue
        mx = max(X)
        L = mx + rnd.choice([0, 0, 0, 0, 1, 2, 3, rnd.randint(0, 30)])
        # window position
        if mode < 0.5 and mx >= 26:
            c = max(k for k in X if k % 13 == 0) // 13 if any(k % 13 == 0 for k in X) else 7
            c = max(c, 2)
            r = pplus(c) if pplus(c) >= 7 else 7
            Q, mn, starts = sb[r]
            j1 = rnd.choice(starts) + Q * rnd.randint(0, 1000) if rnd.random() < 0.7 else rnd.randint(1, 10 ** 6)
            lo = max(1, j1 * c - rnd.randint(0, c - 1))
        else:
            lo = rnd.choice([1, rnd.randint(1, 50), rnd.randint(1, 10 ** 4), rnd.randint(1, 10 ** 9)])
            if mode >= 0.5 and mode < 0.6:
                Q, mn, starts = sb[rnd.choice([7, 11, 13])]
                lo = rnd.choice(starts) + Q * rnd.randint(0, 50)
                if lo == 0:
                    lo = Q
        hi = lo + L - 1
        st['inst'] += 1
        df = dagger_fails(X, lo, hi)
        assert check_H(X, lo, hi, 0) == (not df)
        if not df:
            st['dagger_ok'] += 1
            try:
                mu = construct(X, lo, hi, 0, True)
            except Fail as e:
                print("CONSTRUCTION FAILED although (dagger) holds:", sorted(X), lo, hi, e.args, flush=True)
                raise
            verify(X, lo, hi, mu)
        else:
            st['dagger_fail'] += 1
            try:
                mu = construct(X, lo, hi, 0, False)
                verify(X, lo, hi, mu)
                st['fail_construct_ok'] += 1
            except Fail:
                pass
            if match_exists(X, lo, hi, 'plus'):
                st['fail_plus_match'] += 1
            if match_exists(X, lo, hi, 'gamma'):
                st['fail_gamma_match'] += 1
            else:
                st['fail_no_gamma'] += 1
                if len(ex) < 5:
                    ex.append((sorted(X), lo, hi, df))
        # Lemma Sm / Sm+ on the 11-smooth part (no hypothesis needed)
        X11 = set(k for k in X if k % 13)
        if X11:
            mu = construct(X11, lo, hi, 0, False)   # must never fail (Lemma Sm+)
            verify(X11, lo, hi, mu)
            st['sm11'] += 1
    print("suite B stats", st, "t=%.0f" % (time.time() - t0))
    print("examples without Gamma-matching:", ex)


def suite_C(budget, seed):
    """every critical c <= cmax: ALL (|W|, offset) with exactly 13 multiples of c, J in every
    minimal block (two lifts each); maximal (dagger)-admissible subsets of all 13-smooth numbers <= |W|;
    additionally |W| slightly larger than 14c-1 is impossible (then 14 multiples), so this is the full range."""
    rnd = random.Random(seed)
    t0 = time.time()
    sb = special_blocks()
    sm_all = smooth_upto(PR, 6000)
    clist = [c for c in smooth_upto(PR, 400) if pplus(c) >= 7]
    st = dict(windows=0, sets=0, dagger_fail_windows=0, full_plus_nomatch=0)
    done = []
    for c in clist:
        if time.time() - t0 > budget:
            break
        r = pplus(c)
        Q, mn, starts = sb[r]
        for L in range(13 * c, 14 * c):
            Xfull = [k for k in sm_all if k <= L]
            for s in range(L - 13 * c, c):
                for st0 in starts:
                    for lift in (0, rnd.randint(1, 10 ** 6)):
                        j1 = st0 + Q * lift
                        lo = j1 * c - s
                        if lo < 1:
                            continue
                        hi = lo + L - 1
                        assert hi // c - (lo - 1) // c == 13
                        st['windows'] += 1
                        sets, fails = maximal_sets(Xfull, lo, hi)
                        if fails:
                            st['dagger_fail_windows'] += 1
                            if not match_exists(Xfull, lo, hi, 'plus'):
                                st['full_plus_nomatch'] += 1
                        for X in sets:
                            st['sets'] += 1
                            mu = construct(X, lo, hi, 0, False)
                            verify(X, lo, hi, mu)
        done.append(c)
    print("suite C: complete for c in", done)
    print("suite C stats", st, "t=%.0f" % (time.time() - t0))


if __name__ == "__main__":
    which = sys.argv[1]
    budget = float(sys.argv[2])
    seed = int(sys.argv[3])
    if which == 'A':
        suite_A(budget, seed)
    elif which == 'C':
        suite_C(budget, seed)
    else:
        suite_B(budget, seed)
