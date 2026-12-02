# Referee library (independent of the author's code).
from math import gcd

def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    i = 3
    while i * i <= n:
        if n % i == 0:
            return False
        i += 2
    return True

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

def related(k, b):
    q = k // gcd(k, b)
    return q == 1 or is_prime(q)

def smooth_numbers(primes, bound):
    res = [1]
    for p in primes:
        new = []
        for v in res:
            w = v
            while w <= bound:
                new.append(w)
                w *= p
        res = new
    return sorted(v for v in res if v >= 2)

def neighbours(k, x, M, pf=None):
    """right ids (0..M-1 <-> x+1..x+M) adjacent to k: multiples of k/p, p | k prime"""
    if pf is None:
        pf = prime_factors(k)
    s = set()
    for p in pf:
        d = k // p
        f = ((x + d) // d) * d
        s.update(range(f - x - 1, M, d))
    return s

def hopcroft_karp(adj, nR):
    """adj: list (left) of lists of right ids. returns (matchL, matchR)."""
    nL = len(adj)
    matchL = [-1] * nL
    matchR = [-1] * nR
    for u in range(nL):
        for v in adj[u]:
            if matchR[v] < 0:
                matchL[u] = v
                matchR[v] = u
                break
    while True:
        dist = [-1] * nL
        q = [u for u in range(nL) if matchL[u] < 0]
        if not q:
            break
        for u in q:
            dist[u] = 0
        found = False
        qi = 0
        while qi < len(q):
            u = q[qi]
            qi += 1
            du = dist[u] + 1
            for v in adj[u]:
                w = matchR[v]
                if w < 0:
                    found = True
                elif dist[w] < 0:
                    dist[w] = du
                    q.append(w)
        if not found:
            break
        it = [0] * nL
        for root in range(nL):
            if matchL[root] >= 0:
                continue
            stack = [root]
            vs = []
            while stack:
                u = stack[-1]
                au = adj[u]
                advanced = False
                done = False
                while it[u] < len(au):
                    v = au[it[u]]
                    it[u] += 1
                    w = matchR[v]
                    if w < 0:
                        vs.append(v)
                        for uu, vv in zip(stack, vs):
                            matchL[uu] = vv
                            matchR[vv] = uu
                        done = True
                        break
                    if dist[w] == dist[u] + 1:
                        stack.append(w)
                        vs.append(v)
                        advanced = True
                        break
                if done:
                    break
                if not advanced:
                    dist[u] = -2
                    stack.pop()
                    if vs:
                        vs.pop()
    return matchL, matchR

def hall_certificate(adj, matchL, matchR):
    """If matching not saturating: return Hall violator (list of left ids) found by
    alternating BFS from unmatched left vertices; verified |N(S)| < |S|."""
    nL = len(adj)
    seenL = [False] * nL
    q = [u for u in range(nL) if matchL[u] < 0]
    for u in q:
        seenL[u] = True
    qi = 0
    NR = set()
    while qi < len(q):
        u = q[qi]
        qi += 1
        for v in adj[u]:
            if v not in NR:
                NR.add(v)
                w = matchR[v]
                assert w >= 0  # else augmenting path exists
                if not seenL[w]:
                    seenL[w] = True
                    q.append(w)
    S = q
    N = set()
    for u in S:
        N.update(adj[u])
    assert len(N) < len(S)
    return S, N

def match_set(elems, x, M, extra_free_needed=0):
    """Max matching of elems (list of ints >=2, all <= M not required) into window x+1..x+M
    in the true graph.  Elements with a guaranteed degree >= len(elems)+extra are matched last
    greedily (always possible) and are left out of the real matching.
    Returns (deficiency, violator or None)."""
    T = len(elems) + extra_free_needed
    low = []
    adj = []
    for k in elems:
        pf = prime_factors(k)
        if max((M * p) // k for p in pf) >= T:
            continue
        low.append(k)
        adj.append(sorted(neighbours(k, x, M, pf)))
    matchL, matchR = hopcroft_karp(adj, M)
    # validate matching
    seen = set()
    for u, v in enumerate(matchL):
        if v >= 0:
            assert v not in seen and related(low[u], x + 1 + v)
            seen.add(v)
    d = sum(1 for v in matchL if v < 0)
    if d == 0:
        return 0, None
    S, N = hall_certificate(adj, matchL, matchR)
    return d, ([low[u] for u in S], sorted(x + 1 + v for v in N))

# ---- the construction in the proof of Lemma Sm (own implementation) ----
class ConstructionFailure(Exception):
    pass

def construct(primes, i, X, lo, hi):
    """S_i: X list of ints >=2 with prime factors in primes[i:], window [lo,hi] of consecutive
    positive integers with hi-lo+1 >= max X.  Returns dict k -> mu(k), images coprime to Q_i."""
    if not X:
        return {}
    if i >= len(primes):
        raise ConstructionFailure(("nonempty X at last level", X))
    assert lo >= 1 and hi - lo + 1 >= max(X), (i, X, lo, hi)
    p = primes[i]
    Q = 1
    for q in primes[:i]:
        Q *= q
    X1 = [k for k in X if k % p == 0 and k != p]
    X3 = [k for k in X if k in primes]
    X2 = [k for k in X if k % p != 0 and k not in primes]
    assert len(X1) + len(X2) + len(X3) == len(X)
    mu = {}
    if X1:
        lo2 = -(-lo // p)
        hi2 = hi // p
        Y = [k // p for k in X1]
        if not (hi2 - lo2 + 1 >= max(Y) and lo2 >= 1):
            raise ConstructionFailure(("W/p too small", i, lo, hi, max(Y)))
        nu = construct(primes, i, Y, lo2, hi2)
        for k in X1:
            mu[k] = p * nu[k // p]
    mu2 = construct(primes, i + 1, X2, lo, hi)
    for k in X2:
        assert k not in mu
        mu[k] = mu2[k]
    used = set(mu.values())
    if len(used) != len(X1) + len(X2):
        raise ConstructionFailure(("collision between X1 and X2 images", i, lo, hi))
    for b in used:
        if not (lo <= b <= hi and gcd(b, Q) == 1):
            raise ConstructionFailure(("image not coprime to Q_i / outside", i, b))
    b = lo
    for k in X3:
        while b <= hi and (gcd(b, Q) != 1 or b in used):
            b += 1
        if b > hi:
            raise ConstructionFailure(("no free host coprime to Q_i for prime", i, k, lo, hi, len(X)))
        mu[k] = b
        used.add(b)
        b += 1
    return mu

def check_construction(primes, X, x, M):
    mu = construct(primes, 0, sorted(X), x + 1, x + M)
    assert len(mu) == len(X)
    vals = set()
    for k in X:
        b = mu[k]
        assert x + 1 <= b <= x + M and related(k, b) and b not in vals, (k, b)
        vals.add(b)
    return True
