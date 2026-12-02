"""Erdos #709: blocks of length 2M+1 that do NOT contain distinct multiples of 2, 3, ..., M.

Any such block gives a Hall violator S inside {2..M} and hence f(|S|) >= (2M+1-1)/max(S) > 2
(more precisely f(|S|) >= (L - 1)/max(S) with L the block length).

For each M we test block starts m (block = m+1 .. m+L, L = 2M+1):
  m = M (the Erdos-Pomerance position), and optionally starts near multiples of lcm(1..K).
Matching: greedy from the largest a down (fewest multiples), then augmenting paths.

  python p709_range.py M1 M2 [extra]      extra = also try structured starts
"""
from __future__ import annotations

import sys
from math import gcd


def lcm_upto(k):
    l = 1
    for a in range(2, k + 1):
        l = l * a // gcd(l, a)
    return l


def matching_deficiency(A, m, L):
    """Return (deficiency, match) for A into block m+1..m+L."""
    nA = len(A)
    adj = []
    for a in A:
        first = (-(m + 1)) % a
        adj.append(range(first, L, a))
    owner = [-1] * L
    mate = [-1] * nA
    # greedy, largest a first (A given in decreasing order)
    for i in range(nA):
        for r in adj[i]:
            if owner[r] < 0:
                owner[r] = i
                mate[i] = r
                break
    # augment
    def aug(i, seen):
        for r in adj[i]:
            if not seen[r]:
                seen[r] = 1
                if owner[r] < 0 or aug(owner[r], seen):
                    owner[r] = i
                    mate[i] = r
                    return True
        return False

    defi = 0
    for i in range(nA):
        if mate[i] < 0:
            if not aug(i, bytearray(L)):
                defi += 1
    return defi, adj, owner, mate


def violator(A, adj, owner, mate):
    """Smallest-ish Hall violator: alternating closure from each unmatched left vertex, greedily pruned."""
    best = None
    for f0 in [i for i in range(len(A)) if mate[i] < 0]:
        S = {f0}
        stack = [f0]
        while stack:
            i = stack.pop()
            for r in adj[i]:
                j = owner[r]
                if j >= 0 and j not in S:
                    S.add(j)
                    stack.append(j)
        S = sorted(S)
        changed = True
        while changed:
            changed = False
            for i in sorted(S, key=lambda t: A[t]):  # try dropping small a first
                T = [t for t in S if t != i]
                if not T:
                    continue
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
    return sorted(A[t] for t in best), len(U)


def main():
    M1, M2 = int(sys.argv[1]), int(sys.argv[2])
    extra = len(sys.argv) > 3
    sys.setrecursionlimit(1000000)
    found = 0
    for M in range(M1, M2 + 1):
        A = list(range(M, 1, -1))
        L = 2 * M + 1
        starts = [M]
        if extra:
            for K in (6, 10, 12, 30, 60):
                P = lcm_upto(min(K, M))
                for off in range(0, L + 1, max(1, L // 12)):
                    starts.append(P * 7 - off)
        for m in starts:
            if m < 0:
                continue
            d, adj, owner, mate = matching_deficiency(A, m, L)
            if d > 0:
                S, nU = violator(A, adj, owner, mate)
                print("M=%d start=%d L=%d deficiency=%d  minimal violator |S|=%d |U|=%d max(S)=%d  => f(%d) >= %.4f  S=%s" % (
                    M, m, L, d, len(S), nU, max(S), len(S), (L - 1) / max(S), S if len(S) <= 40 else str(S[:20]) + "..."), flush=True)
                found += 1
                break
        if M % 200 == 0:
            print("... M=%d done, failures so far %d" % (M, found), flush=True)
    print("done M=%d..%d, failing M: %d" % (M1, M2, found))


if __name__ == "__main__":
    main()
