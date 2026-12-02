"""Erdos Problem #709: small values of f(n).

f(n) = inf{c : for every A of n distinct integers >= 2, every block of >= c*max(A) consecutive
integers contains distinct x_a with a | x_a}.  With L*(A) = least L such that every block of
length L works (blocks only get easier when longer), f(n) = sup_A (L*(A) - 1) / max(A).

Facts used:
  * f(n) >= 2 for n >= 2: the pair a < b, b = a + 1, fails on the 2a - 1 integers around a
    common multiple, so (L* - 1)/b >= (2a - 1)/(a + 1) -> 2.
  * f(n) > 2 iff some set S and some block W of length L >= 2 max(S) + 1 violate Hall's
    condition: |N_W(S)| < |S|, N_W(S) = elements of W divisible by some a in S. (Extra
    elements of A do not matter; n = |S| suffices since f is nondecreasing.)

Modes
  exh3 N          : L*(A) for every 3-set with max <= N by brute force over all block
                    positions; checks the hand formula L* - 1 = max(2b - 1, c - 1).
  search L1 L2 R K seed : hill-climbing over block positions (x mod lcm, coordinate by
                    coordinate over prime powers) for Hall violators S inside
                    [ceil(L/K), (L-1)//2] in blocks of length L; prints the smallest violator
                    found for each L.
"""
from __future__ import annotations

import itertools
import math
import random
import sys
from math import gcd


def lcm(a, b):
    return a // gcd(a, b) * b


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(n + 1) if s[i]]


def max_matching(adj, nright):
    """adj[i] = list of right vertices of left vertex i. Kuhn's algorithm."""
    match_r = [-1] * nright

    def try_(i, seen):
        for r in adj[i]:
            if not seen[r]:
                seen[r] = True
                if match_r[r] < 0 or try_(match_r[r], seen):
                    match_r[r] = i
                    return True
        return False

    size = 0
    for i in range(len(adj)):
        if try_(i, [False] * nright):
            size += 1
    return size, match_r


def block_ok(A, x, L):
    """Distinct multiples for all of A in x+1..x+L?"""
    adj = []
    for a in A:
        first = (-(x + 1)) % a
        adj.append(list(range(first, L, a)))
    size, _ = max_matching(adj, L)
    return size == len(A)


def Lstar(A):
    """Least L such that every block of length L works (check all x mod lcm(A))."""
    P = 1
    for a in A:
        P = lcm(P, a)
    L = max(A)
    while True:
        if all(block_ok(A, x, L) for x in range(P)):
            return L
        L += 1


def run_exh3(N):
    worst = (0, None)
    bad = 0
    count = 0
    for A in itertools.combinations(range(2, N + 1), 3):
        a, b, c = A
        Ls = Lstar(A)
        count += 1
        pred = max(2 * b - 1, c - 1) + 1
        if Ls != pred:
            bad += 1
            print("FORMULA FAIL", A, Ls, pred, flush=True)
        r = (Ls - 1) / c
        if r > worst[0]:
            worst = (r, A)
    print("exh3 N=%d: %d sets, formula failures %d, largest (L*-1)/max = %.4f at %s" % (N, count, bad, worst[0], worst[1]))


# ---------------------------------------------------------------- search for violators

def deficient_set(Sc, x, L):
    """Return a Hall violator inside Sc for block x+1..x+L (minimised greedily), or None."""
    adj = []
    for a in Sc:
        first = (-(x + 1)) % a
        adj.append(list(range(first, L, a)))
    size, match_r = max_matching(adj, L)
    if size == len(Sc):
        return None
    matched_left = set(i for i in match_r if i >= 0)
    # alternating-path closure from an unmatched left vertex gives a violator
    free = [i for i in range(len(Sc)) if i not in matched_left]
    best = None
    for f0 in free:
        S = {f0}
        stack = [f0]
        while stack:
            i = stack.pop()
            for r in adj[i]:
                j = match_r[r]
                if j >= 0 and j not in S:
                    S.add(j)
                    stack.append(j)
        S = sorted(S)
        # greedy minimisation
        changed = True
        while changed:
            changed = False
            for i in list(S):
                T = [t for t in S if t != i]
                if T:
                    U = set()
                    for t in T:
                        U.update(adj[t])
                    if len(U) < len(T):
                        S = T
                        changed = True
                        break
        if best is None or len(S) < len(best):
            best = S
    U = set()
    for t in best:
        U.update(adj[t])
    return [Sc[i] for i in best], sorted(U)


def score(Sc, x, L):
    """(deficiency, -#covered positions): larger is 'closer' to a violation."""
    adj = []
    cov = set()
    for a in Sc:
        first = (-(x + 1)) % a
        m = list(range(first, L, a))
        adj.append(m)
        cov.update(m)
    size, _ = max_matching(adj, L)
    return (len(Sc) - size, -len(cov))


def crt(res):
    x, m = 0, 1
    for q, r in res.items():
        # solve x' = x mod m, x' = r mod q (q prime power, coprime to m)
        t = ((r - x) * pow(m, -1, q)) % q
        x += m * t
        m *= q
    return x


def run_search(L1, L2, R, K, seed):
    rng = random.Random(seed)
    overall = {}
    for L in range(L1, L2 + 1):
        hi = (L - 1) // 2
        lo = max(2, -(-L // K))
        Sc = list(range(lo, hi + 1))
        if len(Sc) < 2:
            continue
        ps = primes_upto(hi)
        mods = {}
        for p in ps:
            q = p
            while q * p <= hi:
                q *= p
            mods[p] = q
        best_for_L = None
        for _ in range(R):
            res = {mods[p]: rng.randrange(mods[p]) for p in ps}
            x = crt(res)
            cur = score(Sc, x, L)
            for sweep in range(6):
                improved = False
                for p in rng.sample(ps, len(ps)):
                    q = mods[p]
                    keep = res[q]
                    bestr, bests = keep, cur
                    for r in range(q):
                        res[q] = r
                        s = score(Sc, crt(res), L)
                        if s > bests:
                            bestr, bests = r, s
                    res[q] = bestr
                    if bests > cur:
                        cur = bests
                        improved = True
                if not improved:
                    break
            if cur[0] > 0:
                x = crt(res)
                S, U = deficient_set(Sc, x, L)
                if best_for_L is None or len(S) < len(best_for_L[0]):
                    best_for_L = (S, U, x)
        if best_for_L:
            S, U, x = best_for_L
            ratio = (L - 1) / max(S)
            print("L=%d: violator |S|=%d |U|=%d S=%s U(offsets)=%s x=%d  => f(%d) >= %.4f" % (
                L, len(S), len(U), S, U, x, len(S), ratio), flush=True)
            n = len(S)
            if n not in overall or ratio > overall[n][0]:
                overall[n] = (ratio, L, S, x)
        else:
            print("L=%d: none found" % L, flush=True)
    print("summary (n: best ratio found):")
    for n in sorted(overall):
        print("  n=%d  f(n) >= %.4f  (L=%d, S=%s)" % (n, overall[n][0], overall[n][1], overall[n][2]))


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    mode = sys.argv[1]
    if mode == "exh3":
        run_exh3(int(sys.argv[2]))
    else:
        run_search(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]))
