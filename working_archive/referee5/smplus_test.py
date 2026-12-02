"""Lemma Sm+ : two independent numerical checks.

(1) My own implementation of the recursive construction of subsection 7.1
    (X1 / X2 / X3 split, primes peeled in increasing order).  For each
    instance check: injective, image in W, k ~ mu(k) from the definition,
    gcd(mu(k), Q_i) = 1 at top level i = 0 trivially, and the extra property
    mu(k) % (k / P+(k)) == 0.
(2) Independent of the construction: in the *restricted* graph
    k -- b  iff  (k/P+(k)) | b   (primes: all b)
    test by maximum matching that the set of ALL 11-smooth k in [2, L] is
    saturated in every tested window of length L.  (If the full set is
    saturated so is every subset, and a longer window contains a window of
    length max X.)
"""
import random, sys
from math import gcd, prod
from r5lib import prime_factors, adjacent, max_matching

PR = [2, 3, 5, 7, 11]


def smooth_upto(L, primes=PR):
    out = [1]
    for p in primes:
        new = []
        for v in out:
            w = v
            while w <= L:
                new.append(w)
                w *= p
        out = new
    return sorted(v for v in out if v >= 2)


def is_prime(k):
    return prime_factors(k) == [k]


class Fail(Exception):
    pass


def construct(X, lo, n, i):
    """X: list of ints >= 2 with prime factors in PR[i:]; W = {lo..lo+n-1}.
    Requires n >= max X.  Returns dict mu."""
    if not X:
        return {}
    if n < max(X):
        raise Fail("precondition |W| >= max X violated")
    if i >= 5:
        raise Fail("level 5 with nonempty X")
    p = PR[i]
    X1 = [k for k in X if k % p == 0 and k != p]
    X3 = [k for k in X if is_prime(k)]
    X2 = [k for k in X if k % p != 0 and not is_prime(k)]
    assert len(X1) + len(X2) + len(X3) == len(X)
    mu = {}
    if X1:
        lo2 = -(-lo // p)
        hi2 = (lo + n - 1) // p
        nu = construct([k // p for k in X1], lo2, hi2 - lo2 + 1, i)
        for k in X1:
            mu[k] = p * nu[k // p]
    if X2:
        mu2 = construct(X2, lo, n, i + 1)
        for k in X2:
            if mu2[k] in mu.values():
                raise Fail("X2 value collides with X1 value")
            mu[k] = mu2[k]
    Qi = prod(PR[:i])
    for v in mu.values():
        if gcd(v, Qi) != 1:
            raise Fail("value not coprime to Q_i")
    if X3:
        used = set(mu.values())
        free = [b for b in range(lo, lo + n) if gcd(b, Qi) == 1 and b not in used]
        if len(free) < len(X3):
            raise Fail("not enough free coprime elements for primes")
        # adversarial choice: take them in random order
        random.shuffle(free)
        for k, b in zip(X3, free):
            mu[k] = b
    return mu


def check_instance(X, lo, n):
    mu = construct(X, lo, n, 0)
    assert set(mu) == set(X)
    vals = list(mu.values())
    assert len(set(vals)) == len(vals), "not injective"
    for k, b in mu.items():
        assert lo <= b < lo + n
        assert adjacent(k, b), (k, b)
        P = prime_factors(k)[-1]
        if b % (k // P) != 0:
            return (k, b)
    return None


def windows_for(L, rnd):
    yield 1
    yield 2
    for _ in range(3):
        yield rnd.randrange(1, 10**9)
    # window containing / centred on highly divisible numbers
    for H in (2310, 2**10 * 3**5 * 5**3 * 7**2 * 11, 30030 * 2310, 2**20 * 3**10):
        for off in (0, 1, L // 2, L - 1, L):
            lo = H * rnd.randrange(1, 50) - off
            if lo >= 1:
                yield lo


def part1(rnd):
    n_inst = 0
    bad = []
    Ls = list(range(2, 400)) + [rnd.randrange(400, 20000) for _ in range(150)] + [50000, 100000, 200000]
    for L in Ls:
        full = smooth_upto(L)
        if not full:
            continue
        for lo in windows_for(L, rnd):
            for mode in range(3):
                if mode == 0:
                    X = full
                elif mode == 1:
                    X = [k for k in full if rnd.random() < 0.5]
                else:
                    X = [k for k in full if rnd.random() < 0.15]
                if not X:
                    continue
                n = max(X) if rnd.random() < 0.7 else L   # |W| >= max X
                r = check_instance(X, lo, n)
                n_inst += 1
                if r:
                    bad.append((L, lo, n, r))
    print("part 1: construction instances:", n_inst, " failures of the extra property:", len(bad))
    if bad:
        print(bad[:5])


def part2(rnd):
    n_inst = 0
    nfail = 0
    Ls = list(range(2, 300)) + [rnd.randrange(300, 3000) for _ in range(40)]
    for L in Ls:
        full = smooth_upto(L)
        if not full:
            continue
        info = []
        for k in full:
            P = prime_factors(k)[-1]
            info.append(k // P)
        for lo in windows_for(L, rnd):
            masks = []
            for d in info:
                first = (-lo) % d       # position of first multiple of d
                m = 0
                for j in range(first, L, d):
                    m |= 1 << j
                masks.append(m)
            size, viol = max_matching(masks)
            n_inst += 1
            if viol is not None:
                nfail += 1
                print("RESTRICTED GRAPH NOT SATURATED", L, lo, [full[i] for i in viol])
    print("part 2: restricted-graph matchings:", n_inst, " failures:", nfail)


def part2_exhaustive():
    """All windows, restricted graph, for small L (period = lcm of the k/P+(k))."""
    from r5lib import lcm
    tot = 0
    nfail = 0
    for L in range(2, 41):
        full = smooth_upto(L)
        ds = [k // prime_factors(k)[-1] for k in full]
        per = 1
        for d in ds:
            per = lcm(per, d)
        if per > 400000:
            continue
        for lo in range(1, per + 1):
            masks = []
            for d in ds:
                first = (-lo) % d
                m = 0
                for j in range(first, L, d):
                    m |= 1 << j
                masks.append(m)
            size, viol = max_matching(masks)
            tot += 1
            if viol is not None:
                nfail += 1
    print("part 2 exhaustive (L <= 40 where period <= 4e5): windows:", tot, " failures:", nfail)


if __name__ == "__main__":
    rnd = random.Random(2026)
    random.seed(7)
    part1(rnd)
    part2(rnd)
    part2_exhaustive()
