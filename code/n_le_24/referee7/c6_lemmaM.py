# Sanity test of Lemma M (Part A) together with the conclusion of Theorem S'':
# random A with |A| <= 24, window of length max A; find a maximum matching in Gamma(A, I)
# (must saturate A), then build B as in the proof of Lemma M and verify prod A | prod B, |B| <= 2|A|.
import sys
import math
import random
import time
from engine import prime_factors


def kuhn(adj, nleft):
    match_r = {}

    def aug(u, seen):
        for b in adj[u]:
            if b in seen:
                continue
            seen.add(b)
            w = match_r.get(b)
            if w is None or aug(w, seen):
                match_r[b] = u
                return True
        return False

    size = 0
    for u in range(nleft):
        if aug(u, set()):
            size += 1
    return size, match_r


def vp(n, p):
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


def main(budget, seed):
    rnd = random.Random(seed)
    t0 = time.time()
    cnt = 0
    maxratio = 0
    while time.time() - t0 < budget:
        n = rnd.randint(1, 24)
        Mx = rnd.choice([30, 60, 120, 250, 500])
        mode = rnd.random()
        if mode < 0.4:
            A = set(rnd.sample(range(2, Mx + 1), min(n, Mx - 1)))
        else:
            # biased: numbers with large facets (close to the maximum, smooth)
            pool = [k for k in range(Mx // 2, Mx + 1) if max(prime_factors(k)) <= 23]
            A = set(rnd.sample(pool, min(n, len(pool))))
        A = sorted(A)
        M = A[-1]
        x = rnd.choice([rnd.randint(0, 10 ** 9), rnd.randint(0, 100), math.lcm(*range(1, 30)) * rnd.randint(1, 50) - rnd.randint(0, M)])
        I = list(range(x + 1, x + M + 1))
        adj = []
        for a in A:
            fs = [a // p for p in prime_factors(a)]
            nb = set()
            for d in fs:
                b = ((x + d) // d) * d
                while b <= x + M:
                    nb.add(b)
                    b += d
            adj.append(sorted(nb))
        size, match_r = kuhn(adj, len(A))
        assert size == len(A), ("NO SATURATING MATCHING", A, x)
        mu = {A[u]: b for b, u in match_r.items()}
        # Lemma M construction
        B = set(mu.values())
        primes = sorted(set(p for a in A for p in prime_factors(a)))
        for p in primes:
            used = {}
            owed = 0
            for a in A:
                g = math.gcd(a, mu[a])
                used[mu[a]] = vp(g, p)
                owed += vp(a, p) - vp(g, p)
                assert vp(a, p) - vp(g, p) in (0, 1)
            # free units
            b = ((x + p) // p) * p
            while owed > 0 and b <= x + M:
                free = vp(b, p) - used.get(b, 0)
                take = min(free, owed)
                if take > 0:
                    owed -= take
                    B.add(b)
                b += p
            assert owed == 0, ("not enough free units", A, x, p)
        PA = math.prod(A)
        PB = math.prod(B)
        assert PB % PA == 0
        assert len(B) <= 2 * len(A)
        maxratio = max(maxratio, len(B) / len(A))
        cnt += 1
    print("Lemma M / Theorem sanity: %d random (A,x) with |A|<=24: saturating matching always found, B built with prod A | prod B and |B| <= 2|A| (max |B|/|A| = %.3f)" % (cnt, maxratio))


if __name__ == "__main__":
    main(float(sys.argv[1]), int(sys.argv[2]))
