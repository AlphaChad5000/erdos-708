# Referee check 1: Lemma 9.1 (exact identity), and on the same random instances
# Lemmas 9.2, 9.3, 9.4, 9.5 and the pair inequality of Theorem A, all from the raw definitions.
# Pure Python, exact integer arithmetic.  Written from scratch.
import random, sys, time
from fractions import Fraction
from itertools import product

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]

PR = primes_upto(200)

def val(n, p):
    v = 0
    while n % p == 0:
        n //= p; v += 1
    return v

def Om(n, P):
    return sum(val(n, p) for p in P)

def om_list(n, P):
    return [p for p in P if n % p == 0]

def pos(t):
    return t if t > 0 else 0

def N(d, x, M):
    return (x + M) // d - x // d

stats = dict(inst=0, id91=0, l92=0, l93=0, l94=0, l95=0, pairs=0, pairs_thin=0,
             pair_fail=0, pair_fail_thin=0, pair_fail_remark=0, H2neg=0, forests=0,
             eps_bad=0, with_big_prime=0, far=0, near0=0, min_slack=None)
first_pair_fail = None

def check(P, M, x, do_forest=False):
    global first_pair_fail
    P = sorted(P)
    I = range(x + 1, x + M + 1)
    stats['inst'] += 1
    if any(p > M for p in P): stats['with_big_prime'] += 1
    if x > 10 ** 6: stats['far'] += 1
    if x <= 2: stats['near0'] += 1
    OmI = [Om(b, P) for b in I]
    Omk = [Om(k, P) for k in range(1, M + 1)]
    omI = [om_list(b, P) for b in I]
    omk = [om_list(k, P) for k in range(1, M + 1)]
    lhsOm = sum(pos(t - 1) for t in OmI) - sum(pos(t - 2) for t in Omk)
    lhsom = sum(pos(len(t) - 1) for t in omI) - sum(pos(len(t) - 2) for t in omk)
    # E, E1
    E = 0; E1 = 0
    for p in P:
        j = 1
        while p ** j <= x + M:
            e = N(p ** j, x, M) - M // (p ** j)
            if e not in (0, 1):
                stats['eps_bad'] += 1
            E += e
            if j == 1: E1 += e
            j += 1
    SI = sum(1 for t in OmI if t == 0)
    S0 = sum(1 for t in Omk if t == 0)
    S1 = sum(1 for t in Omk if t == 1)
    S2 = sum(1 for t in Omk if t >= 2)
    assert S0 + S1 + S2 == M
    # Lemma 9.1
    assert lhsOm == E + SI - S0 + S2, ("L9.1", P, M, x)
    stats['id91'] += 1
    if lhsOm < 0:
        stats['H2neg'] += 1
        print("H2[P] VIOLATION", P, M, x, lhsOm)
    if stats['min_slack'] is None or lhsOm < stats['min_slack']:
        stats['min_slack'] = lhsOm
    # Lemma 9.2: intermediate identity and inequality
    mid = (E - E1) + sum(pos(len(t) - 1) for t in omI) - sum(len(t) - min(o, 2) for t, o in zip(omk, Omk))
    assert mid == lhsOm, ("L9.2 identity", P, M, x)
    assert E >= E1
    for t, o in zip(omk, Omk):
        assert len(t) - min(o, 2) <= pos(len(t) - 2)
    assert lhsOm >= lhsom, ("L9.2", P, M, x)
    stats['l92'] += 1
    # Lemma 9.3 from the definitions
    sig = {}; tau = {}
    for a_i, q in enumerate(P):
        for p in P[a_i + 1:]:
            s_ = 0
            for b, t in zip(I, omI):
                if t and t[0] == q and b % p == 0:
                    s_ += 1
            t_ = 0
            for k, t in zip(range(1, M + 1), omk):
                if t and t[0] == q and k % p == 0 and any(q < r < p for r in t):
                    t_ += 1
            sig[(q, p)] = s_; tau[(q, p)] = t_
    assert sum(sig.values()) == sum(pos(len(t) - 1) for t in omI), ("L9.3 sigma", P, M, x)
    assert sum(tau.values()) == sum(pos(len(t) - 2) for t in omk), ("L9.3 tau", P, M, x)
    stats['l93'] += 1
    # Lemma 9.4 and Theorem A pairwise
    lam = sum(Fraction(1, p) for p in P)
    thin = lam <= Fraction(1, 2)
    for (q, p), s_ in sig.items():
        L = M // (q * p)
        lb = L - sum(L // r + 1 for r in P if r < q)
        ub = sum(L // r for r in P if q < r < p)
        assert s_ >= lb, ("L9.4(i)", P, M, x, q, p)
        assert tau[(q, p)] <= ub, ("L9.4(ii)", P, M, x, q, p)
        stats['pairs'] += 1
        if thin: stats['pairs_thin'] += 1
        # the remark after Theorem A: only needs sum over r<p, r!=q <= 1/2 for pairs with a third prime between
        between = any(q < r < p for r in P)
        remark_ok = (not between) or sum(Fraction(1, r) for r in P if r < p and r != q) <= Fraction(1, 2)
        if s_ < tau[(q, p)]:
            stats['pair_fail'] += 1
            if first_pair_fail is None:
                first_pair_fail = (P, M, x, q, p, s_, tau[(q, p)])
            if thin:
                stats['pair_fail_thin'] += 1
                print("THEOREM A PAIR VIOLATION", P, M, x, q, p, s_, tau[(q, p)])
            if remark_ok:
                stats['pair_fail_remark'] += 1
                print("REMARK PAIR VIOLATION", P, M, x, q, p, s_, tau[(q, p)])
    stats['l94'] += 1
    # Lemma 9.5 for every anchor
    for a in P:
        rhs = sum(1 for k, t in zip(range(1, M + 1), omk) if k % a == 0 and len(t) >= 2) \
              - sum(pos(len(t) - 2) for k, t in zip(range(1, M + 1), omk) if k % a != 0)
        assert lhsOm >= rhs, ("L9.5", P, M, x, a)
        # the chain inside the proof
        c1 = sum(len(t) - 1 for b, t in zip(I, omI) if b % a == 0)
        c2 = sum(N(a * p, x, M) for p in P if p != a)
        c3 = sum(M // (a * p) for p in P if p != a)
        c4 = sum(len(t) - 1 for k, t in zip(range(1, M + 1), omk) if k % a == 0)
        assert sum(pos(len(t) - 1) for t in omI) >= c1 == c2 >= c3 == c4, ("L9.5 chain", P, M, x, a)
    stats['l95'] += 1
    # forests: any spanning tree F gives sum_b (omega-1)^+ >= sum_{edges} N(pp') >= sum floor(M/pp'),
    # and the star at the smallest prime maximises sum floor(M/pp').
    if do_forest and 2 <= len(P) <= 6:
        r = len(P)
        star = sum(M // (P[0] * p) for p in P[1:])
        tot = sum(pos(len(t) - 1) for t in omI)
        codes = product(range(r), repeat=r - 2) if r > 2 else [()]
        for code in codes:
            # Pruefer decode
            deg = [1] * r
            for c in code: deg[c] += 1
            edges = []
            code_l = list(code)
            import heapq
            leaves = [i for i in range(r) if deg[i] == 1]
            heapq.heapify(leaves)
            for c in code_l:
                l = heapq.heappop(leaves)
                edges.append((l, c)); deg[c] -= 1
                if deg[c] == 1: heapq.heappush(leaves, c)
            u = heapq.heappop(leaves); v = heapq.heappop(leaves)
            edges.append((u, v))
            fN = sum(N(P[i] * P[j], x, M) for i, j in edges)
            fF = sum(M // (P[i] * P[j]) for i, j in edges)
            assert tot >= fN >= fF, ("forest bound", P, M, x, edges)
            assert fF <= star, ("star not best", P, M, x, edges, fF, star)
            stats['forests'] += 1

def main():
    rng = random.Random(708)
    t0 = time.time()
    small = PR[:12]          # primes up to 37
    # (a) systematic small block: all subsets of {2,3,5,7,11,13}, M up to 40, x in 0..60 step, plus some far windows
    base = [2, 3, 5, 7, 11, 13]
    for mask in range(1, 64):
        P = [base[i] for i in range(6) if mask >> i & 1]
        for M in range(1, 41):
            for x in (0, 1, 2, 3, 5, 7, 11, 29, 30, 59, 209, 210, 2309, 30029, 30030 - M // 2, 10 ** 9 + 7, 2 ** 40 - 1, 3 ** 20 - M // 2):
                check(P, M, max(0, x), do_forest=(M % 13 == 0 and x in (0, 29)))
    # (b) random: P subset of primes up to 199 (so primes > M occur), random M, x of all sizes
    while time.time() - t0 < 150:
        kP = rng.randint(1, 7)
        pool = rng.choice([PR[:6], PR[:12], PR[:25], PR])
        P = rng.sample(pool, min(kP, len(pool)))
        M = rng.choice([rng.randint(1, 30), rng.randint(1, 120), rng.randint(100, 400)])
        mode = rng.randint(0, 5)
        if mode == 0: x = rng.randint(0, 5)
        elif mode == 1: x = rng.randint(0, 2000)
        elif mode == 2: x = rng.randint(10 ** 6, 10 ** 15)
        elif mode == 3:
            # common multiple of P (with prime powers) in the middle of the window
            c = 1
            for p in P: c *= p ** rng.randint(1, 3)
            x = max(0, c * rng.randint(1, 50) - rng.randint(0, M))
        elif mode == 4:
            # window starting just after / ending just before a high prime power
            p = rng.choice(P); j = rng.randint(1, 12)
            x = max(0, p ** j + rng.randint(-M, 2))
        else:
            x = rng.randint(0, 10 ** 5)
        check(P, M, x, do_forest=(rng.random() < 0.05))
    print("elapsed %.1fs" % (time.time() - t0))
    for k, v in stats.items(): print("%-18s %s" % (k, v))
    print("first pair failure (sigma<tau) seen:", first_pair_fail)

if __name__ == "__main__":
    main()
