"""Test 1b: Statement (M) itself, exhaustively over all window positions for small (p, L).

For fixed p and L the existence of the injection depends on the window {a+1..a+L}
only through a modulo P = lcm{ m_p(u) : u in S_p(L) }, because a source u may use b
exactly when m_p(u) | b.  So a = 0..P-1 covers every window.

Sources with the same smooth part have the same neighbours, so the matching is
computed on classes (smooth part d, multiplicity n_d) and updated when the window
slides by one.  The class computation is compared with a literal maximum matching
(common.M_injection) on all positions for small L and on a random sample otherwise.
Usage: python test1b_M_exhaustive.py [seconds]
"""
from __future__ import annotations

import math
import random
import sys
import time
from collections import Counter

from common import M_injection, check_M_map, smooth_part, sources

BUDGET = float(sys.argv[1]) if len(sys.argv) > 1 else 120.0
rng = random.Random(708)

PLAN = [  # (p, largest L, share of the time budget)
    (2, 400, 0.2),
    (3, 600, 1),
    (29, 260, 1),
    (31, 278, 1),
    (37, 300, 1),
    (41, 300, 1),
    (23, 252, 2),
    (11, 274, 8),
    (17, 220, 12),
    (19, 246, 14),
    (5, 600, 20),
    (13, 207, 22),
    (7, 300, 25),
]


def augment(host: dict, d0: int, lo: int, hi: int) -> bool:
    """One augmenting path for a unit of class d0 into the window [lo, hi]."""
    visited = {d0}
    parent = {}
    stack = [d0]
    seen = set()
    while stack:
        d = stack.pop()
        for b in range(-(-lo // d) * d, hi + 1, d):
            if b in seen:
                continue
            seen.add(b)
            d2 = host.get(b)
            if d2 is None:
                host[b] = d
                while d != d0:
                    bprev, dprev = parent[d]
                    host[bprev] = dprev
                    d = dprev
                return True
            if d2 not in visited:
                visited.add(d2)
                parent[d2] = (b, d)
                stack.append(d2)
    return False


def class_deficiency(p: int, L: int, a: int) -> int:
    """Number of sources left unmatched by a maximum matching into {a+1..a+L} (from scratch)."""
    n = Counter(smooth_part(u, p) for u in sources(L, p))
    host: dict[int, int] = {}
    lo, hi = a + 1, a + L
    left = 0
    for d in sorted(n, reverse=True):
        for _ in range(n[d]):
            if not augment(host, d, lo, hi):
                left += 1
    return left


def sweep(p: int, Lmax: int, deadline: float):
    positions = 0
    failures = []
    literal = 0
    literal_mismatch = 0
    L_done = 0
    for L in range(1, Lmax + 1):
        if time.time() > deadline:
            break
        srcs = sources(L, p)
        if not srcs:
            L_done = L
            continue
        n = Counter(smooth_part(u, p) for u in srcs)
        ds = sorted(n)
        period = math.lcm(*ds)
        host = {u: smooth_part(u, p) for u in srcs}  # a = 0: the identity map
        deficit = {d: 0 for d in ds}
        positions += 1
        for a in range(1, period):
            d = host.pop(a, None)  # the element a leaves the window, a + L enters
            if d is not None:
                deficit[d] += 1
            lo, hi = a + 1, a + L
            bad = 0
            for d0 in ds:
                while deficit[d0] > 0:
                    if augment(host, d0, lo, hi):
                        deficit[d0] -= 1
                    else:
                        break
                bad += deficit[d0]
            positions += 1
            if bad:
                failures.append((p, L, a, bad))
            if L <= 30 or rng.random() < 0.005:
                literal += 1
                J = list(range(lo, hi + 1))
                phi, S = M_injection(p, L, J)
                ok = len(phi) == len(S)
                if ok and not check_M_map(p, L, J, phi):
                    literal_mismatch += 1
                if ok != (bad == 0):
                    literal_mismatch += 1
        L_done = L
    return L_done, positions, failures, literal, literal_mismatch


def main():
    t0 = time.time()
    total_pos = 0
    total_fail = []
    unit = BUDGET * 0.8 / sum(w for _, _, w in PLAN)
    print("exhaustive part: every window position modulo the period")
    carry = 0.0
    for p, Lmax, wgt in PLAN:
        t1 = time.time()
        deadline = t1 + unit * wgt + carry
        L_done, pos, fails, lit, mism = sweep(p, Lmax, deadline)
        carry = max(0.0, deadline - time.time())
        total_pos += pos
        total_fail += fails
        print(
            f"p={p:2d}: all L <= {L_done:3d} (planned {Lmax}), positions {pos:7d}, "
            f"(M) failures {len(fails)}, literal cross-checks {lit} (mismatches {mism}), "
            f"{time.time() - t1:.1f} s"
        )
    print(f"exhaustive total: positions {total_pos}, (M) failures {len(total_fail)}")
    for f in total_fail[:20]:
        print("   FAILURE (p, L, a, unmatched) =", f)

    # random larger instances
    print("random part: larger L, random positions")
    cnt = 0
    fail = []
    primes = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41]
    while time.time() - t0 < BUDGET:
        p = rng.choice(primes)
        L = rng.randint(p, 700)
        a = rng.choice([rng.randint(0, 10**4), rng.randint(0, 10**9), rng.randint(0, 10**15)])
        left = class_deficiency(p, L, a)
        cnt += 1
        if left:
            fail.append((p, L, a, left))
    print(f"random instances {cnt}, (M) failures {len(fail)}")
    for f in fail[:20]:
        print("   FAILURE (p, L, a, unmatched) =", f)
    print(f"elapsed {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
