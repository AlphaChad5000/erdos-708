"""Referee-5 library: written from scratch, independent of the author's code.

Graph: k ~ b  iff  k/gcd(k,b) is 1 or a prime
       iff  (k/p) | b for some prime p | k   (k >= 2).
Window I = {x+1, ..., x+M}; position j (0 <= j < M) stands for the integer x+1+j.
Neighbourhoods are stored as Python-int bitmasks over positions.
"""
from math import gcd
import sys

sys.setrecursionlimit(10000)


def prime_factors(n):
    out = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def lcm(a, b):
    return a // gcd(a, b) * b


def adjacent(k, b):
    """Definition, used only for cross-checks."""
    q = k // gcd(k, b)
    if q == 1:
        return True
    return len(prime_factors(q)) == 1 and prime_factors(q)[0] == q


class WindowGraph:
    """Precomputation for a fixed window length M and degree cap."""

    def __init__(self, M, cap=17, L=None):
        # L = window length (default M, as in the theorem); L != M only for
        # positive controls.
        self.M = M
        self.cap = cap
        if L is None:
            L = M
        self.L = L
        # potential candidates: composite k <= M such that the *minimum*
        # possible size of each facet, floor(pM/k), is <= cap.
        self.K = []          # list of (k, [facet divisors k/p])
        ds = set()
        for k in range(4, M + 1):
            pf = prime_factors(k)
            if pf == [k]:
                continue      # prime
            if all((p * L) // k <= cap for p in pf):
                facets = [k // p for p in pf]
                self.K.append((k, facets))
                ds.update(facets)
        self.ds = sorted(ds)
        self.period = 1
        for d in self.ds:
            self.period = lcm(self.period, d)
        # mask[d][r] = positions j in [0,L) with j % d == r
        self.mask = {}
        for d in self.ds:
            base = 0
            for j in range(0, L, d):
                base |= 1 << j
            full = (1 << L) - 1
            self.mask[d] = [(base << r) & full for r in range(d)]

    def candidates(self, x):
        """All composite k <= M with |N(k) ∩ I| <= cap, with neighbourhood masks."""
        cap = self.cap
        mask = self.mask
        ks = []
        ms = []
        s = -(x + 1)
        for k, facets in self.K:
            m = 0
            for d in facets:
                m |= mask[d][s % d]
            if m.bit_count() <= cap:
                ks.append(k)
                ms.append(m)
        return ks, ms


def max_matching(masks):
    """Kuhn's algorithm on bitmask adjacency.

    Returns (size, violator) where violator is None if all left vertices are
    matched, else a list of left indices X with |N(X)| = |X| - 1 (the set
    reached by the failed alternating search).
    """
    n = len(masks)
    order = sorted(range(n), key=lambda i: masks[i].bit_count())
    owner = {}
    used = 0
    size = 0
    for i in order:
        free = masks[i] & ~used
        if free:
            b = free & -free
            owner[b] = i
            used |= b
            size += 1
            continue
        # augmenting search (iterative DFS)
        visited = 0
        reached = [i]
        stack = [(i, masks[i])]
        parent_bit = {}      # left vertex -> bit through which it was reached
        parent_left = {}     # bit -> left vertex from which bit was explored
        found = None
        while stack:
            v, rem = stack[-1]
            rem &= ~visited
            if not rem:
                stack.pop()
                continue
            b = rem & -rem
            visited |= b
            stack[-1] = (v, rem & ~b)
            parent_left[b] = v
            if not (used & b):
                found = b
                break
            w = owner[b]
            parent_bit[w] = b
            reached.append(w)
            stack.append((w, masks[w]))
        if found is None:
            return size, reached
        # flip along the path
        b = found
        while True:
            v = parent_left[b]
            owner[b] = v
            used |= b
            if v == i:
                break
            b = parent_bit[v]
        size += 1
    return size, None


def union_mask(masks, idxs):
    m = 0
    for i in idxs:
        m |= masks[i]
    return m


def min_violator_size(masks, limit=18):
    """Exact: smallest |X| with |N(X)| < |X|, searching |X| <= limit.

    Only called in the (never yet observed) event that the candidate set is
    not matchable.  Branch-and-bound over subsets, small instances only.
    Returns (size, subset) or (None, None).
    """
    n = len(masks)
    order = sorted(range(n), key=lambda i: masks[i].bit_count())
    best = [None, None]

    def rec(start, chosen, m):
        if chosen and m.bit_count() < len(chosen):
            if best[0] is None or len(chosen) < best[0]:
                best[0] = len(chosen)
                best[1] = list(chosen)
            return
        if len(chosen) >= limit:
            return
        if best[0] is not None and len(chosen) + 1 >= best[0]:
            return
        for t in range(start, n):
            i = order[t]
            m2 = m | masks[i]
            if m2.bit_count() > limit - 1:
                continue
            chosen.append(i)
            rec(t + 1, chosen, m2)
            chosen.pop()

    rec(0, [], 0)
    return best[0], best[1]


def check_window(G, x):
    """Returns None if candidate set is matchable, else details."""
    ks, ms = G.candidates(x)
    if not ks:
        return None
    size, viol = max_matching(ms)
    if viol is None:
        return None
    X = [ks[i] for i in viol]
    return {"M": G.M, "x": x, "violator": sorted(X),
            "N_size": union_mask(ms, viol).bit_count(),
            "ncand": len(ks)}
