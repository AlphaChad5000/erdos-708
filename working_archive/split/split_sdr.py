"""split_sdr.py -- a different route for long windows: split every element in two and give all parts DISTINCT multiples.
For a set A of n integers <= M and a window I = (x, x+M]: write each a = d*e (balanced: d as close to sqrt(a) as a
divisor allows), and look for distinct b in I, one for each part, with part | b.  If all 2n parts get one, the
hosts form B with prod A | prod B and |B| <= 2n (Lemma S).  This script measures how many parts are left without
a host (maximum bipartite matching), for several kinds of sets and hostile windows.
Usage: python split_sdr.py n seed"""
import sys, random, math
from math import gcd
import networkx as nx
n = int(sys.argv[1]) if len(sys.argv) > 1 else 200
rnd = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
def primes_upto(m):
    s = bytearray([1]) * (m + 1); s[:2] = b"\0\0"
    for i in range(2, int(m ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(m + 1) if s[i]]
PR = primes_upto(2 * n)
def factor(a):
    f = []
    for q in PR:
        while a % q == 0: f.append(q); a //= q
        if a == 1: break
    if a > 1: f.append(a)
    return f
def divisors(a):
    ds = [1]
    f = factor(a); i = 0
    while i < len(f):
        q = f[i]; j = i
        while j < len(f) and f[j] == q: j += 1
        ds = [d * q ** t for d in ds for t in range(j - i + 1)]; i = j
    return ds
def balanced(a):
    r = math.isqrt(a); best = min(divisors(a), key=lambda d: abs(math.log(d) - math.log(a) / 2))
    return best, a // best
def smooth_random(M, lo):                     # random 2n-smooth number in (lo, M]
    while True:
        a = 1
        while True:
            q = rnd.choice(PR) if rnd.random() < .7 else rnd.choice(PR[:30])
            if a * q > M: break
            a *= q
        if a > lo: return a
def make(kind, M):
    A = set()
    if kind == "top":                          # smooth numbers in the top half
        while len(A) < n: A.add(smooth_random(M, M // 2))
    elif kind == "any":
        while len(A) < n: A.add(smooth_random(M, M // (4 * n)))
    elif kind == "cluster":                    # multiples of one smooth g, cofactors up to about 3n
        g = smooth_random(M // (3 * n), M // (6 * n))
        ts = rnd.sample(range(2, M // g + 1), min(n, M // g - 1))
        A = {g * t for t in ts if max(factor(t)) < 2 * n}
    elif kind == "triples":                    # products of three primes near M^(1/3)
        r = round(M ** (1 / 3)); cand = [q for q in PR if 0.5 * r < q <= r]
        tries = 0
        while len(A) < n and tries < 100000:
            tries += 1
            if len(cand) < 3: break
            q = rnd.sample(cand, 3); a = q[0] * q[1] * q[2]
            if a <= M: A.add(a)
    return sorted(A)
def window(kind, parts, M):
    if kind == "random": return rnd.randrange(10 ** 30, 10 ** 31)
    L = 1
    for v in set(parts): L = L * v // gcd(L, v)
    if kind == "centre": return L * rnd.randrange(1, 9) - rnd.randrange(1, M)       # a common multiple of all parts inside
    if kind == "start": return L * rnd.randrange(1, 9)                               # like the initial segment
def deficiency(A, M, wk):
    parts = []
    for a in A:
        d, e = balanced(a)
        for v in (d, e):
            if v > 1: parts.append(v)
    x = window(wk, parts, M)
    G = nx.Graph(); top = []
    cap = 2 * len(parts) + 2
    for i, v in enumerate(parts):
        first = (x // v + 1) * v; k = (x + M) // v - x // v
        if k >= cap: continue                 # more multiples than parts in all: always placeable afterwards
        top.append(("p", i)); G.add_node(("p", i))
        for j in range(k): G.add_edge(("p", i), first + j * v)
    if not top: return 0, len(parts), 0
    m = nx.bipartite.hopcroft_karp_matching(G, top_nodes=top)
    matched = sum(1 for t in top if t in m)
    return len(top) - matched, len(parts), len(top)
print("n =", n)
for mu in (1.2, 1.5, 1.8, 2.0, 2.3, 2.7):
    M = int(n ** mu)
    for kind in ("top", "any", "cluster", "triples"):
        A = make(kind, M)
        if len(A) < n // 4: continue
        out = []
        for wk in ("random", "centre", "start"):
            df, np_, nh = deficiency(A, M, wk)
            out.append("%s: %d left of %d (%d hard)" % (wk, df, np_, nh))
        print("M = n^%.1f = %-9d %-8s |A|=%-4d  %s" % (mu, M, kind, len(A), " ; ".join(out)), flush=True)
