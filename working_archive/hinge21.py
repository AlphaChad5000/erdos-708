"""Statements (EX) and (EX=): the matching (M) with exact patterns except where a smooth number pays.

For a prime p, the pattern of an integer is its part made of the primes below p.
Sources are the u <= L with a prime factor >= p, hosts are the window elements,
licences are the p-smooth numbers w <= L.

(EX): the sources can be sent injectively to hosts so that each source either
lands on a host with exactly its own pattern, or lands on a host b whose pattern
is a proper multiple of its own and receives its own licence w with pattern(b)
dividing w.

(EX=): the same with w = pattern(b). So the hosts used above their source have
distinct patterns, each at most L.

Sources with the same pattern are interchangeable, and exact use can be taken
maximal (an exchange argument), so both are flow problems on patterns: the
deficit r(d) = (s(d) - n(d))^+ must flow to left-over hosts
l(d') = (n(d') - s(d'))^+ with d | d', d != d', and on to licences.

  python hinge21.py exh LMAX [exact]      every window position modulo the true period,
                                          for the pairs (L, p) whose period is at most CAP
  python hinge21.py rand LMAX N SEED [exact]
"""
from __future__ import annotations

import random
import sys
from collections import deque
from math import gcd

EXACT = False
CAP = 3000000


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(n + 1) if s[i]]


def split(u, small):
    m = 1
    for q in small:
        while u % q == 0:
            u //= q
            m *= q
    return m, u


class Dinic:
    def __init__(self, n):
        self.n = n
        self.g = [[] for _ in range(n)]

    def add(self, a, b, c):
        self.g[a].append([b, c, len(self.g[b])])
        self.g[b].append([a, 0, len(self.g[a]) - 1])

    def bfs(self, s, t):
        self.lv = [-1] * self.n
        self.lv[s] = 0
        dq = deque([s])
        while dq:
            v = dq.popleft()
            for to, c, _ in self.g[v]:
                if c > 0 and self.lv[to] < 0:
                    self.lv[to] = self.lv[v] + 1
                    dq.append(to)
        return self.lv[t] >= 0

    def dfs(self, v, t, f):
        if v == t:
            return f
        while self.it[v] < len(self.g[v]):
            e = self.g[v][self.it[v]]
            to, c, rev = e
            if c > 0 and self.lv[v] < self.lv[to]:
                d = self.dfs(to, t, min(f, c))
                if d > 0:
                    e[1] -= d
                    self.g[to][rev][1] += d
                    return d
            self.it[v] += 1
        return 0

    def maxflow(self, s, t):
        fl = 0
        while self.bfs(s, t):
            self.it = [0] * self.n
            while True:
                f = self.dfs(s, t, 10 ** 9)
                if f == 0:
                    break
                fl += f
        return fl


def prepare(L, p, allp):
    small = [q for q in allp if q < p]
    s = {}
    lic = []
    for u in range(1, L + 1):
        m, rest = split(u, small)
        if rest > 1:
            s[m] = s.get(m, 0) + 1
        else:
            lic.append(u)
    return small, s, lic


def check(L, x, small, s, lic):
    """Returns (total deficit, shortfall of the flow)."""
    n = {}
    for b in range(x + 1, x + L + 1):
        m, _ = split(b, small)
        n[m] = n.get(m, 0) + 1
    dem = {d: s[d] - n.get(d, 0) for d in s if s[d] > n.get(d, 0)}
    need = sum(dem.values())
    if need == 0:
        return 0, 0
    left = {d: n[d] - s.get(d, 0) for d in n if n[d] > s.get(d, 0) and d <= L}
    dl = list(dem)
    hl = list(left)
    N = 2 + len(dl) + 2 * len(hl) + len(lic)
    S, T = 0, 1
    D0 = 2
    H0 = D0 + len(dl)
    W0 = H0 + 2 * len(hl)
    G = Dinic(N)
    for i, d in enumerate(dl):
        G.add(S, D0 + i, dem[d])
        for j, h in enumerate(hl):
            if h != d and h % d == 0:
                G.add(D0 + i, H0 + 2 * j, 10 ** 9)
    for j, h in enumerate(hl):
        G.add(H0 + 2 * j, H0 + 2 * j + 1, left[h])
        for k, w in enumerate(lic):
            if (w == h) if EXACT else (w % h == 0):
                G.add(H0 + 2 * j + 1, W0 + k, 1)
    for k in range(len(lic)):
        G.add(W0 + k, T, 1)
    return need, need - G.maxflow(S, T)


def lcm_list(v):
    l = 1
    for a in v:
        l = l * a // gcd(l, a)
    return l


def run_exh(LMAX):
    allp = primes_upto(LMAX)
    tot = nondeg = worst = maxneed = 0
    skipped = done = 0
    for L in range(2, LMAX + 1):
        for p in allp:
            if p > L or p < 5:
                continue
            small, s, lic = prepare(L, p, allp)
            # The pattern of a host matters exactly when it is <= L, so the
            # true period is the product of q^(a+1) with q^a <= L < q^(a+1).
            period = 1
            for q in small:
                qa = q
                while qa <= L:
                    qa *= q
                period *= qa
            if period > CAP:
                skipped += 1
                continue
            done += 1
            for x in range(period):
                need, short = check(L, x, small, s, lic)
                tot += 1
                if need:
                    nondeg += 1
                    maxneed = max(maxneed, need)
                if short:
                    worst = max(worst, short)
                    print("FAIL L=%d p=%d x=%d need=%d short=%d" % (L, p, x, need, short), flush=True)
    print("exhaustive L<=%d exact=%s: %d pairs (L,p) done over a full period, %d skipped (period > %d)"
          % (LMAX, EXACT, done, skipped, CAP))
    print("  %d windows, %d with a deficit, largest deficit %d, worst shortfall %d"
          % (tot, nondeg, maxneed, worst))


def hostile_x(L, small, rng, kind):
    if kind == 0:
        return rng.randrange(10 ** 12)
    x = 0
    mod = 1
    for q in small:
        qa = q
        while qa * q <= L:
            qa *= q
        r = rng.randrange(qa) if kind == 1 else (qa - rng.randrange(1, min(qa, L) + 1)) % qa
        while x % qa != r:
            x += mod
        mod *= qa
        if mod > 10 ** 30:
            break
    return x


def run_rand(LMAX, N, seed):
    rng = random.Random(seed)
    allp = primes_upto(LMAX)
    tot = nondeg = worst = maxneed = 0
    for _ in range(N):
        L = rng.randrange(20, LMAX + 1)
        p = rng.choice([q for q in allp if 5 <= q <= L // 2])
        small, s, lic = prepare(L, p, allp)
        x = hostile_x(L, small, rng, rng.randrange(3))
        need, short = check(L, x, small, s, lic)
        tot += 1
        if need:
            nondeg += 1
            maxneed = max(maxneed, need)
        if short:
            worst = max(worst, short)
            print("FAIL L=%d p=%d x=%d need=%d short=%d" % (L, p, x, need, short), flush=True)
    print("sampled L<=%d exact=%s: %d windows, %d with a deficit, largest deficit %d, worst shortfall %d"
          % (LMAX, EXACT, tot, nondeg, maxneed, worst))


if __name__ == "__main__":
    sys.setrecursionlimit(100000)
    if sys.argv[-1] == "exact":
        EXACT = True
    if sys.argv[1] == "exh":
        run_exh(int(sys.argv[2]))
    else:
        run_rand(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
