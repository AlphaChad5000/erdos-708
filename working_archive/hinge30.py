"""Direct test of Proposition 9.22' (the peeling of 9.22 with the primes in any order).

For random p, L, windows J and up-sets U (given by random generators), this
1. computes D(U) = #{b in J : m_p(b) in U} - #{u <= L : P+(u) >= p, m_p(u) in U} directly;
2. runs the peeling: n = first element of U in the lexicographic order of exponent
   vectors read in the order pi; q0 = the last prime of n in the order pi;
   R = n * {s : every prime of s comes at or after q0 in pi}; checks that no other
   element of U divides an element of R; checks that the block contribution equals
   Z_S(J/n) - #{t <= L/n : t coprime to S, t not p-smooth} (S = primes before q0);
3. checks that the contributions add up to D(U) and reports any negative block.

  python hinge30.py SEED NTRIALS
Also cross-checks hinge29.check_S against a brute-force window minimum for small sets.
"""
from __future__ import annotations

import random
import sys
from math import gcd

import numpy as np

import hinge29


def smooth_part(b, Q):
    m = 1
    for r in Q:
        while b % r == 0:
            b //= r
            m *= r
    return m, b  # (p-smooth part, p-rough part)


def exps(n, order):
    e = []
    for r in order:
        k = 0
        while n % r == 0:
            n //= r
            k += 1
        e.append(k)
    return tuple(e)


def smooth_numbers_upto(N, Q):
    out = [1]
    for r in Q:
        new = []
        for m in out:
            x = m
            while x <= N:
                new.append(x)
                x *= r
        out = new
    return sorted(out)


def trial(rng, p, Q, order, stats):
    L = rng.randint(1, 400)
    mode = rng.random()
    if mode < 0.5:
        x = rng.randint(0, 3000)
    else:
        # put a highly divisible number near the window
        base = 1
        for r in Q:
            base *= r ** rng.randint(0, 2)
        x = max(0, base * rng.randint(1, 5) - rng.randint(0, L))
    J = range(x + 1, x + L + 1)
    maxJ = x + L
    sm = smooth_numbers_upto(maxJ, Q)
    smset = set(sm)
    # random generators among smooth numbers in [2, maxJ]
    cand = [m for m in sm if m >= 2 and m <= max(2, min(maxJ, rng.choice([L, 4 * L, maxJ])))]
    if not cand:
        return
    k = rng.randint(1, min(8, len(cand)))
    G = rng.sample(cand, k)
    U = sorted(m for m in sm if any(m % g == 0 for g in G))
    Uset = set(U)

    def in_U(m):
        return m in Uset

    # direct D(U)
    left = sum(1 for b in J if in_U(smooth_part(b, Q)[0]))
    right = 0
    for u in range(1, L + 1):
        m, t = smooth_part(u, Q)
        if t > 1 and in_U(m):
            right += 1
    D = left - right

    # peeling
    pos = {r: i for i, r in enumerate(order)}
    cur = set(U)
    total = 0
    while cur:
        n = min(cur, key=lambda m: exps(m, order))
        if n == 1:
            # D(cur) = Psi_p(L)
            blk = sum(1 for u in range(1, L + 1) if u in smsetL) if False else None
            break
        primes_n = [r for r in order if n % r == 0]
        q0 = primes_n[-1]
        S = [r for r in order if pos[r] < pos[q0]]
        R = set()
        for m in cur:
            if m % n == 0:
                s = m // n
                if all(pos[r] >= pos[q0] for r in Q if s % r == 0):
                    R.add(m)
        # no other element of cur divides an element of R
        others = cur - R
        for m in R:
            for d in others:
                if m % d == 0:
                    stats["bad_partition"] += 1
                    break
        # block contribution, directly and by the formula
        blk_direct = sum(1 for b in J if smooth_part(b, Q)[0] in R)
        for u in range(1, L + 1):
            mm, t = smooth_part(u, Q)
            if t > 1 and mm in R:
                blk_direct -= 1
        PS = 1
        for r in S:
            PS *= r
        Jn = [b // n for b in J if b % n == 0]
        Z = sum(1 for j in Jn if gcd(j, PS) == 1)
        ell = L // n
        X = sum(1 for t in range(1, ell + 1) if gcd(t, PS) == 1 and smooth_part(t, Q)[1] > 1)
        blk_formula = Z - X
        if blk_direct != blk_formula:
            stats["formula_mismatch"] += 1
        if blk_formula < 0:
            stats["negative_block"] += 1
            stats.setdefault("neg_examples", []).append((p, L, x, n, blk_formula))
        total += blk_direct
        cur = others
        # cur must still be an up-set within [1, maxJ]
    if total != D:
        stats["sum_mismatch"] += 1
    stats["trials"] += 1
    stats["minD"] = min(stats.get("minD", 10 ** 9), D)


smsetL = set()


def brute_check_S(S, p):
    """Brute force: min over all windows (mod prod S) for every l < prod S."""
    P = 1
    for r in S:
        P *= r
    n = 2 * P + 2
    cop = np.ones(n + 1, dtype=np.int64)
    cop[0] = 0
    for r in S:
        cop[0::r] = 0
    C = np.concatenate(([0], np.cumsum(cop[1:])))
    lpf = hinge29.largest_prime_factor_table(P + 1)
    starts = np.arange(P)
    xcount = 0
    for l in range(1, P):
        if gcd(l, P) == 1 and lpf[l] >= p:
            xcount += 1
        zmin = int((C[starts + l] - C[starts]).min())
        if zmin < xcount:
            return False, l
    return True, None


def worst_start(S, ell):
    """A start x (window x+1..x+ell) with the fewest integers coprime to prod S."""
    P = 1
    for r in S:
        P *= r
    n = P + ell + 1
    cop = np.ones(n + 1, dtype=np.int64)
    cop[0] = 0
    for r in S:
        cop[0::r] = 0
    C = np.concatenate(([0], np.cumsum(cop[1:])))
    starts = np.arange(P)
    z = C[starts + ell] - C[starts]
    return int(starts[int(np.argmin(z))])


def targeted(rng, p, Q, order, stats, n, S_bad, ell):
    """Window J with J/n equal to a worst window for S_bad, up-set generated by n and random others."""
    x0 = worst_start(S_bad, ell)
    # J/n = {x0+1, ..., x0+ell}; take J = {n*x0 + 1, ..., n*x0 + n*ell}
    L = n * ell
    x = n * x0
    J = range(x + 1, x + L + 1)
    maxJ = x + L
    sm = smooth_numbers_upto(maxJ, Q)
    cand = [m for m in sm if 2 <= m <= L]
    G = [n] + rng.sample(cand, min(len(cand), rng.randint(0, 4)))
    U = sorted(m for m in sm if any(m % g == 0 for g in G))
    Uset = set(U)
    pos = {r: i for i, r in enumerate(order)}
    cur = set(U)
    while cur:
        m0 = min(cur, key=lambda m: exps(m, order))
        q0 = [r for r in order if m0 % r == 0][-1]
        S = [r for r in order if pos[r] < pos[q0]]
        R = {m for m in cur if m % m0 == 0 and all(pos[r] >= pos[q0] for r in Q if (m // m0) % r == 0)}
        PS = 1
        for r in S:
            PS *= r
        Z = sum(1 for b in J if b % m0 == 0 and gcd(b // m0, PS) == 1)
        X = sum(1 for t in range(1, L // m0 + 1) if gcd(t, PS) == 1 and smooth_part(t, Q)[1] > 1)
        if Z - X < 0:
            stats["negative_block"] += 1
        cur -= R
    stats["trials"] += 1


def main():
    if sys.argv[1] == "targeted":
        rng = random.Random(int(sys.argv[2]))
        # control: increasing order, p = 13, n = 11 * m, J/n a worst window for {2,3,5,7} at l = 19
        st = {"trials": 0, "negative_block": 0}
        for m in [1, 2, 3, 5, 7]:
            for _ in range(3):
                targeted(rng, 13, [2, 3, 5, 7, 11], [2, 3, 5, 7, 11], st, 11 * m, [2, 3, 5, 7], 19)
        print("control (increasing order, p=13, targeted bad windows):", st, flush=True)
        # the same windows with the decreasing order
        st = {"trials": 0, "negative_block": 0}
        for m in [1, 2, 3, 5, 7]:
            for _ in range(3):
                targeted(rng, 13, [2, 3, 5, 7, 11], [11, 7, 5, 3, 2], st, 11 * m, [2, 3, 5, 7], 19)
        print("decreasing order on the same kind of windows:", st, flush=True)
        # decreasing order, windows that are worst for the sets the decreasing order uses
        for p, Q in [(13, [2, 3, 5, 7, 11]), (17, [2, 3, 5, 7, 11, 13])]:
            order = sorted(Q, reverse=True)
            st = {"trials": 0, "negative_block": 0}
            for i in range(1, len(Q)):
                S_bad = order[:i]
                q0 = order[i]
                for ell in [p, p + 2, 2 * p, 3 * p + 1]:
                    for e in [1, 2]:
                        targeted(rng, p, Q, order, st, q0 ** e, S_bad, ell)
            print("decreasing order, p=%d, windows worst for its own sets:" % p, st, flush=True)
        return
    if sys.argv[1] == "chain":
        # brute force (R_S) for every prefix of the decreasing order, and for the failing sets
        for p, Q in [(13, [2, 3, 5, 7, 11]), (17, [2, 3, 5, 7, 11, 13])]:
            order = sorted(Q, reverse=True)
            for i in range(1, len(Q)):
                S = order[:i]
                print("p=%d S=%s brute force: %s   check_S: %s" % (p, S, brute_check_S(S, p), hinge29.check_S(set(S), p)), flush=True)
            for S in [[2, 3, 5, 7]] if p == 13 else [[2, 3, 5, 7, 11]]:
                print("p=%d S=%s brute force: %s   check_S: %s" % (p, S, brute_check_S(S, p), hinge29.check_S(set(S), p)), flush=True)
        return
    seed = int(sys.argv[1])
    ntr = int(sys.argv[2])
    rng = random.Random(seed)
    # 1. cross-check hinge29.check_S
    mism = 0
    for p, Q in [(13, [2, 3, 5, 7, 11]), (17, [2, 3, 5, 7, 11, 13])]:
        import itertools
        for size in range(1, len(Q)):
            for S in itertools.combinations(Q, size):
                P = 1
                for r in S:
                    P *= r
                if P > 3000:
                    continue
                a = hinge29.check_S(set(S), p)[0]
                b = brute_check_S(S, p)[0]
                if a != b:
                    mism += 1
                    print("check_S mismatch", S, p, a, b)
    print("check_S vs brute force (all S with prod S <= 3000, p = 13, 17): mismatches =", mism, flush=True)
    # 2. peeling tests with decreasing order
    stats = {"trials": 0, "bad_partition": 0, "formula_mismatch": 0, "negative_block": 0, "sum_mismatch": 0}
    for i in range(ntr):
        p = rng.choice([13, 17])
        Q = [r for r in [2, 3, 5, 7, 11, 13] if r < p]
        order = sorted(Q, reverse=True)
        trial(rng, p, Q, order, stats)
    ex = stats.pop("neg_examples", [])
    print("decreasing order:", stats, flush=True)
    if ex:
        print("negative examples:", ex[:10])
    # 3. control: increasing order must produce negative blocks sometimes for p = 13
    stats2 = {"trials": 0, "bad_partition": 0, "formula_mismatch": 0, "negative_block": 0, "sum_mismatch": 0}
    for i in range(ntr):
        p = 13
        Q = [2, 3, 5, 7, 11]
        trial(rng, p, Q, Q, stats2)
    stats2.pop("neg_examples", None)
    print("control, increasing order p=13:", stats2, flush=True)


if __name__ == "__main__":
    main()
