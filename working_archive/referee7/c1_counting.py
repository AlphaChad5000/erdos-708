# Counting facts C (5 primes, L <= 2^32) and C' (6 primes, L <= 2^40), recomputed from scratch.
import math
import bisect
import numpy as np


def smooth(primes, limit):
    res = [1]
    for p in primes:
        new = []
        for v in res:
            w = v
            while w <= limit:
                new.append(w)
                w *= p
        res = new
    res.sort()
    return res


def m_table(Q):
    """m[r] = least number of integers coprime to Q among r consecutive integers, r = 0..Q-1"""
    cop = np.array([1 if math.gcd(a, Q) == 1 else 0 for a in range(Q)] * 2, dtype=np.int64)
    pref = np.concatenate(([0], np.cumsum(cop)))
    m = [0] * Q
    starts = np.arange(Q)
    for r in range(Q):
        m[r] = int((pref[starts + r] - pref[starts]).min())
    return m


def run(primes, limit, label):
    n = len(primes)
    print("=== %s: primes %s, limit 2^%d ===" % (label, primes, round(math.log2(limit))))
    failures_all = []
    for i in range(0, n):
        Q = math.prod(primes[:i])
        R = primes[i:]
        phi = math.prod(p - 1 for p in primes[:i])
        mt = m_table(Q)

        def m(L):
            return phi * (L // Q) + mt[L % Q]

        sm = [v for v in smooth(R, limit) if v >= 2]
        fails = []
        mintight = None
        for idx, L in enumerate(sm):
            s = idx + 1
            mm = m(L)
            if s > mm:
                fails.append((L, s, mm))
            if mintight is None or mm - s < mintight[0]:
                mintight = (mm - s, L)
        ties = [L for idx, L in enumerate(sm) if m(L) == idx + 1][:12]
        print("level %d: Q=%d, R=%s, #smooth L in [2,limit] = %d, failures (L,s,m) = %s, min slack (m-s,L) = %s, first ties at L = %s"
              % (i, Q, R, len(sm), fails, mintight, ties))
        # after each failing L, step forward until the inequality holds again
        for (L, s, mm) in fails:
            LL = L
            while True:
                LL += 1
                sv = bisect.bisect_right(sm, LL)
                if sv <= m(LL):
                    break
            print("   after failure at L=%d: inequality holds again from L=%d (s=%d, m=%d)" % (L, LL, bisect.bisect_right(sm, LL), m(LL)))
        failures_all.append((i, fails))
        # independent direct check for every L <= 20000 (not only smooth L), m computed by brute force for L<=400
        direct_fail = []
        for L in range(1, 20001):
            sv = bisect.bisect_right(sm, L)
            if sv > m(L):
                direct_fail.append(L)
        print("   direct check all L<=20000: failing L =", direct_fail)
        if Q <= 2310:
            # brute-force m(L) for L <= 60 straight from the definition, over two full periods of starts
            for L in range(1, 61):
                bf = min(sum(1 for a in range(st, st + L) if math.gcd(a, Q) == 1) for st in range(1, Q + 1))
                assert bf == m(L), (i, L, bf, m(L))
    return failures_all


if __name__ == "__main__":
    run([2, 3, 5, 7, 11], 2 ** 32, "fact C")
    run([2, 3, 5, 7, 11, 13], 2 ** 40, "fact C'")
    # the count quoted in the text: 13-smooth values at level 0
    s = smooth([2, 3, 5, 7, 11, 13], 2 ** 40)
    print("13-smooth integers in [1, 2^40]:", len(s), " in [2, 2^40]:", len(s) - 1)
    s = smooth([2, 3, 5, 7, 11], 2 ** 32)
    print("11-smooth integers in [1, 2^32]:", len(s), " in [2, 2^32]:", len(s) - 1)
    # tail constants
    print("41^6 =", 41 ** 6, " 2^40/5 =", 2 ** 40 / 5, 41 ** 6 < 2 ** 40 / 5)
    print("(42/41)^6 =", (42 / 41) ** 6)
    print("33^5 =", 33 ** 5, " 2^32/5 =", 2 ** 32 / 5, 33 ** 5 < 2 ** 32 / 5)
    print("phi(2310)/2310 = 16/77:", 480 * 77 == 16 * 2310, " threshold L >= 480/(16/77-1/5) =", 480 / (16 / 77 - 1 / 5))
    print("phi(210)/210 = 8/35:", 48 * 35 == 8 * 210, " threshold L >= 48/(8/35-1/5) =", 48 / (8 / 35 - 1 / 5))
    # m_l(13) for l = 0..5 and the Jacobsthal-type facts used
    for i, Q in enumerate([1, 2, 6, 30, 210, 2310]):
        mt = m_table(Q) if Q > 13 else None
        def mm(L, Q=Q):
            return min(sum(1 for a in range(st, st + L) if math.gcd(a, Q) == 1) for st in range(1, Q + 1))
        print("m_%d(13) = %d, m_%d(14) = %d" % (i, mm(13), i, mm(14)))
    # longest run of integers not coprime to 210 / 30 / 2310
    for Q in (30, 210, 2310):
        best = 0; cur = 0
        for a in range(1, 2 * Q + 1):
            if math.gcd(a, Q) != 1:
                cur += 1; best = max(best, cur)
            else:
                cur = 0
        print("longest run of integers not coprime to %d: %d" % (Q, best))
