# Referee's own engine (written from scratch).
# Window I = {x+1, ..., x+M}.  k ~ b  iff  k/gcd(k,b) is 1 or a prime
#   iff b is a multiple of some facet k/p (p prime, p | k).
# For a window we build K = {k in [2,M] : |N(k)| <= 23} with neighbourhoods as bitmasks
# (bit i <-> integer x+1+i), compute a maximum matching, and if K is not saturated
# search exactly for X with |N(X)| <= 23 and |X| > |N(X)|.
import sys
import math

LIMIT_H = 23
sys.setrecursionlimit(100000)


def prime_factors(k):
    ps = []
    n = k
    d = 2
    while d * d <= n:
        if n % d == 0:
            ps.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        ps.append(n)
    return ps


_MD = {}


def get_md(M, limit=LIMIT_H):
    key = (M, limit)
    md = _MD.get(key)
    if md is None:
        full = (1 << M) - 1
        cands = []
        need = set()
        for k in range(2, M + 1):
            ps = prime_factors(k)
            dmin = k // ps[-1]
            # |A(dmin)| >= floor(M/dmin); if that exceeds limit, |N(k)| > limit
            if M // dmin > limit:
                continue
            fs = [k // p for p in ps]
            cands.append((k, fs))
            need.update(fs)
        base = {d: sum(1 << (i * d) for i in range((M - 1) // d + 1)) for d in need}
        md = (full, cands, sorted(need), base)
        if len(_MD) > 300:
            _MD.clear()
        _MD[key] = md
    return md


def window_graph(M, x, limit=LIMIT_H):
    """Return (ks, nb): all k in [2,M] with |N(k)| <= limit and their neighbour bitmasks."""
    full, cands, need, base = get_md(M, limit)
    xm = -(x + 1)
    masks = {d: (base[d] << (xm % d)) & full for d in need}
    ks = []
    nb = []
    for k, fs in cands:
        m = 0
        for d in fs:
            m |= masks[d]
        if m.bit_count() <= limit:
            ks.append(k)
            nb.append(m)
    return ks, nb


def prog_mask(M, x, d):
    """bitmask of multiples of d in {x+1..x+M}"""
    full = (1 << M) - 1
    b = sum(1 << (i * d) for i in range((M - 1) // d + 1))
    return (b << ((-(x + 1)) % d)) & full


def nbr_mask(M, x, k):
    m = 0
    for p in prime_factors(k):
        m |= prog_mask(M, x, k // p)
    return m


def matching_deficiency(nb):
    """number of left vertices left unmatched by a maximum matching"""
    n = len(nb)
    order = sorted(range(n), key=lambda i: nb[i].bit_count())
    match_r = {}
    used = 0
    rest = []
    for u in order:
        m = nb[u] & ~used
        if m:
            low = m & -m
            used |= low
            match_r[low] = u
        else:
            rest.append(u)
    if not rest:
        return 0

    def aug(u, seen):
        m = nb[u] & ~seen[0]
        while m:
            low = m & -m
            seen[0] |= low
            w = match_r.get(low)
            if w is None or aug(w, seen):
                match_r[low] = u
                return True
            m = nb[u] & ~seen[0]
        return False

    deficit = 0
    for u in rest:
        if not aug(u, [0]):
            deficit += 1
    return deficit


def find_small_violator(nb, limit=LIMIT_H, cap=300000):
    """Exact search for H = N(X) with |H| <= limit and #{k : N(k) subset H} > |H|.
    A minimal violator is connected, so growth is restricted to connected extensions.
    Returns (H or None, conclusive_flag)."""
    seen = set()
    stack = [m for m in set(nb) if m.bit_count() <= limit]
    while stack:
        H = stack.pop()
        if H in seen:
            continue
        seen.add(H)
        if len(seen) > cap:
            return None, False
        cnt = 0
        ext = []
        for m in nb:
            if m & ~H == 0:
                cnt += 1
            elif m & H:
                H2 = H | m
                if H2.bit_count() <= limit and H2 not in seen:
                    ext.append(H2)
        if cnt > H.bit_count():
            return H, True
        stack.extend(ext)
    return None, True


def check_window(M, x, limit=LIMIT_H):
    """returns (status, info). status: 'ok' (K saturated), 'unsat_ok' (K not saturated but no
    violator with |N(X)|<=limit), 'VIOL' (counterexample), 'incon'."""
    ks, nb = window_graph(M, x, limit)
    if not ks:
        return 'ok', 0
    if matching_deficiency(nb) == 0:
        return 'ok', len(ks)
    H, concl = find_small_violator(nb, limit)
    if H is not None:
        X = [k for k, m in zip(ks, nb) if m & ~H == 0]
        return 'VIOL', (X, H.bit_count())
    if not concl:
        return 'incon', len(ks)
    return 'unsat_ok', len(ks)


def brute_hall(M, x):
    """Brute force over all subsets of [2..M] (tiny M only): is there X with |N(X)|<|X|?"""
    ks = list(range(2, M + 1))
    nb = [nbr_mask(M, x, k) for k in ks]
    n = len(ks)
    # subset DP over neighbourhood unions
    un = [0] * (1 << n)
    for s in range(1, 1 << n):
        low = s & -s
        i = low.bit_length() - 1
        un[s] = un[s ^ low] | nb[i]
        if un[s].bit_count() < s.bit_count():
            return True
    return False


if __name__ == "__main__":
    # self tests
    # 1. definition check of neighbour masks against direct gcd definition
    import random
    rnd = random.Random(1)
    for _ in range(300):
        M = rnd.randint(2, 120)
        x = rnd.randint(0, 10 ** 6)
        for k in range(2, M + 1):
            m = nbr_mask(M, x, k)
            for i in range(M):
                b = x + 1 + i
                q = k // math.gcd(k, b)
                adj = (q == 1) or (len(prime_factors(q)) == 1 and prime_factors(q)[0] == q)
                assert adj == bool((m >> i) & 1), (M, x, k, b)
    print("neighbour masks agree with gcd definition")
    # 2. engine vs brute force over all subsets, M<=13, all x in a full period
    bad = 0
    tot = 0
    for M in range(2, 14):
        per = math.lcm(*range(1, M // 2 + 1)) if M >= 2 else 1
        for x in range(per):
            tot += 1
            bf = brute_hall(M, x)
            st, info = check_window(M, x)
            eng = (st == 'VIOL')
            if bf != eng:
                bad += 1
                print("MISMATCH", M, x, bf, st, info)
    print("brute-force cross-check windows:", tot, "mismatches:", bad)
    # 3. violator finder on a synthetic graph: 3 left vertices sharing 2 right vertices
    nb = [0b11, 0b11, 0b11, 0b1100]
    assert matching_deficiency(nb) == 1
    H, c = find_small_violator(nb)
    assert H == 0b11 and c
    # 4. with limit below neighbourhood size no small violator
    H, c = find_small_violator(nb, limit=1)
    assert H is None and c
    print("synthetic tests passed")
