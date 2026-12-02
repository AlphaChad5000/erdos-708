# Referee 6 library: exact check of one window, own bipartite matching (Kuhn with bitmasks) and
# Dulmage-Mendelsohn style reduction for "is there a Hall violator X with |N(X)| <= CAP".
from math import gcd

def prime_factors(k):
    out = []
    p = 2
    while p * p <= k:
        if k % p == 0:
            out.append(p)
            while k % p == 0:
                k //= p
        p += 1
    if k > 1:
        out.append(k)
    return out

_PF = {}
def pf(k):
    r = _PF.get(k)
    if r is None:
        r = _PF[k] = prime_factors(k)
    return r

def adjacent(k, b):
    q = k // gcd(k, b)
    return q == 1 or (len(pf(q)) == 1 and pf(q)[0] == q)

def prog_mask(d, x, M):
    """bitmask (bit i <-> x+1+i) of multiples of d in (x, x+M]"""
    first = (x // d + 1) * d
    m = 0
    b = first
    top = x + M
    while b <= top:
        m |= 1 << (b - x - 1)
        b += d
    return m

def neighbourhoods(M, x, cap=23, kmin=2):
    """dict k -> bitmask of N(k) for all k in [2, M] with |N(k)| <= cap (no other filter)."""
    pm = {}
    res = {}
    lim = M // (cap + 1)          # a facet d <= M/(cap+1) has >= cap+1 multiples
    for k in range(kmin, M + 1):
        fs = pf(k)
        if fs[-1] > cap:          # A(k/p) has >= p > cap elements
            continue
        ok = True
        for p in fs:
            if k // p <= lim:
                ok = False
                break
        if not ok:
            continue
        m = 0
        for p in fs:
            d = k // p
            v = pm.get(d)
            if v is None:
                v = pm[d] = prog_mask(d, x, M)
            m |= v
        if m.bit_count() <= cap:
            res[k] = m
    return res

def max_matching(nb):
    """nb: dict k -> bitmask. Kuhn's algorithm. Returns (match_k: k->bit index, owner: bit index -> k)."""
    owner = {}
    match = {}
    keys = sorted(nb, key=lambda k: nb[k].bit_count())
    def try_aug(k, seen):
        m = nb[k] & ~seen[0]
        while m:
            low = m & -m
            b = low.bit_length() - 1
            seen[0] |= low
            o = owner.get(b)
            if o is None or try_aug(o, seen):
                owner[b] = k
                match[k] = b
                return True
            m = nb[k] & ~seen[0]
        return False
    for k in keys:
        try_aug(k, [0])
    return match, owner

def dm_deficient_part(nb, match, owner):
    """K-vertices reachable by alternating paths from unmatched K-vertices."""
    stack = [k for k in nb if k not in match]
    D = set(stack)
    seenb = 0
    while stack:
        k = stack.pop()
        m = nb[k] & ~seenb
        seenb |= m
        while m:
            low = m & -m
            b = low.bit_length() - 1
            m ^= low
            o = owner[b]              # must be matched, else the matching was not maximum
            if o not in D:
                D.add(o)
                stack.append(o)
    return D

def small_violator(nb, cap=23):
    """Exact: is there X with |N(X)| < |X| and |N(X)| <= cap?  Returns a violator or None.
    Uses: a minimum violator can be taken inside the DM-deficient part; then brute-force search by
    growing closed sets (only attempted when the deficient part is small)."""
    match, owner = max_matching(nb)
    if len(match) == len(nb):
        return None
    D = dm_deficient_part(nb, match, owner)
    ND = 0
    for k in D:
        ND |= nb[k]
    if ND.bit_count() <= cap:
        return sorted(D)
    # search inside D: for every H that is the union of neighbourhoods ... do a DFS on closure sets
    Dl = sorted(D)
    best = [None]
    seen = set()
    def closure(H):
        return [k for k in Dl if nb[k] & ~H == 0]
    def dfs(H):
        if best[0] is not None or H in seen:
            return
        seen.add(H)
        c = closure(H)
        if len(c) > H.bit_count():
            best[0] = c
            return
        for k in Dl:
            H2 = H | nb[k]
            if H2 != H and H2.bit_count() <= cap:
                dfs(H2)
    dfs(0)
    return best[0] if best[0] is not None else None

def check_window(M, x, cap=23):
    """Returns None if no Hall violator with |N(X)|<=cap exists in window (x, x+M], else the violator."""
    nb = neighbourhoods(M, x, cap)
    if not nb:
        return None
    return small_violator(nb, cap)

def brute_check_window(M, x, cap=23):
    """Slow independent reference: build adjacency by the gcd definition, search all closed sets."""
    ks = []
    nb = {}
    for k in range(2, M + 1):
        m = 0
        for i in range(M):
            if adjacent(k, x + 1 + i):
                m |= 1 << i
        if m.bit_count() <= cap:
            nb[k] = m
    return nb
