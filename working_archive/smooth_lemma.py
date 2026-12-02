"""The smooth-set lemma for Erdos #708.

Lemma Sm.  Let P = {2, 3, 5, 7, 11}.  Every finite set X of P-smooth integers >= 2 has, in
every window I of consecutive integers with |I| >= max X, an injective map mu : X -> I with
k / gcd(k, mu(k)) in {1} u primes.

Proof scheme ("peel the smallest prime").  For i = 0..r and Q_i = p_1...p_i let S(Q_i) be the
statement for sets with prime factors in {p_{i+1},...,p_r}, with hosts required to be coprime
to Q_i.  With p = p_{i+1}:
  * composite multiples of p: divide by p, recurse at the same level in the quotient window;
  * composites coprime to p: recurse at level Q_i * p in the same window (hosts coprime to p);
  * primes: any unused host coprime to Q_i.
The only thing to check is the counting condition
  C(Q_i):  #{k in [2, L] with prime factors in {p_{i+1},...,p_r}}  <=  m_{Q_i}(L)
for all L, where m_Q(L) is the least number of integers coprime to Q among L consecutive.

This script (1) verifies C(Q_i) for all L up to a bound, (2) runs the construction itself on
many windows and checks the output exactly.
"""
import sys, math, random, bisect
from lib708 import factor, primes_upto, crt_shift, random_shift

P = [2, 3, 5, 7, 11]


def m_table(Q):
    """m[r] = min number of integers coprime to Q among r consecutive, for r in [0, Q]."""
    cop = [1 if math.gcd(i, Q) == 1 else 0 for i in range(2 * Q)]
    pre = [0]
    for c in cop:
        pre.append(pre[-1] + c)
    m = [0] * (Q + 1)
    for r in range(1, Q + 1):
        m[r] = min(pre[s + r] - pre[s] for s in range(Q))
    return m


def m_Q(Q, L, tab, phi):
    return phi * (L // Q) + tab[L % Q]


def smooth_numbers(primes, bound):
    out = [1]
    for p in primes:
        new = []
        for v in out:
            w = v
            while w <= bound:
                new.append(w)
                w *= p
        out = new
    return sorted(v for v in out if v >= 2)


def check_counting(bound=10 ** 9, primes=P):
    ok = True
    for i in range(len(primes)):
        Q = math.prod(primes[:i])
        tab = m_table(Q) if Q > 1 else [0, 1]
        phi = sum(1 for t in range(Q) if math.gcd(t, Q) == 1) if Q > 1 else 1
        sm = smooth_numbers(primes[i:], bound)
        worst = None
        for idx, k in enumerate(sm):          # s(L) jumps exactly at smooth numbers; m is nondecreasing
            s = idx + 1
            m = (k if Q == 1 else m_Q(Q, k, tab, phi))
            if s > m:
                ok = False
                print(f"   C({Q}) FAILS at L={k}: smooth count {s} > m={m}")
                break
            if worst is None or m - s < worst[0]:
                worst = (m - s, k, s, m)
        if worst is not None:
            print(f"level Q={Q:4d}, primes {primes[i:]}: {len(sm)} smooth numbers up to {bound}; "
                  f"tightest case L={worst[1]} (count {worst[2]}, hosts {worst[3]})")
    return ok


def failing_lengths(primes, bound=10 ** 6):
    """all (Q, L) at which the counting condition fails (L ranges over every integer)"""
    out = {}
    for i in range(len(primes)):
        Q = math.prod(primes[:i])
        if Q == 1:
            continue
        tab = m_table(Q)
        phi = sum(1 for t in range(Q) if math.gcd(t, Q) == 1)
        sm = smooth_numbers(primes[i:], bound)
        bad = []
        for idx, k in enumerate(sm):
            nxt = sm[idx + 1] if idx + 1 < len(sm) else bound
            for L in range(k, min(nxt, k + Q + 1)):
                if idx + 1 > m_Q(Q, L, tab, phi):
                    bad.append(L)
        if bad:
            out[Q] = (min(bad), max(bad), len(bad))
    return out


def build(X, lo, n, level, primes=P):
    """Recursive construction.  Window = {lo, ..., lo+n-1}.  Returns dict k -> host."""
    X = sorted(X)
    if not X:
        return {}
    Q = math.prod(primes[:level])
    assert n >= X[-1]
    p = primes[level]
    mu = {}
    prim = [k for k in X if len(factor(k)) == 1 and factor(k)[0][1] == 1]
    Xp = [k for k in X if k % p == 0 and k != p]
    rest = [k for k in X if k % p != 0 and k not in prim]
    if Xp:
        first = ((lo + p - 1) // p)             # quotient window: j with p*j in window
        last = (lo + n - 1) // p
        sub = build([k // p for k in Xp], first, last - first + 1, level, primes)
        for k in Xp:
            mu[k] = p * sub[k // p]
    if rest:
        sub = build(rest, lo, n, level + 1, primes)
        mu.update(sub)
    used = set(mu.values())
    it = (b for b in range(lo, lo + n) if math.gcd(b, Q) == 1 and b not in used)
    for k in prim:
        mu[k] = next(it)                         # StopIteration here would mean C(Q) failed
    return mu


def verify(X, lo, n, mu, Q=1):
    assert len(set(mu.values())) == len(mu) == len(X)
    for k in X:
        b = mu[k]
        assert lo <= b < lo + n
        q = k // math.gcd(k, b)
        assert q == 1 or (len(factor(q)) == 1 and factor(q)[0][1] == 1), (k, b)


def nasty_shift(M, rng):
    """window start whose elements near a random position are divisible by high powers of small primes"""
    pos = rng.randrange(1, M + 1)
    conds = []
    for p in [2, 3, 5, 7, 11, 13]:
        q = p
        while q <= M ** 2:
            q *= p
        conds.append(((-pos) % q if rng.random() < 0.7 else rng.randrange(q), q))
    return crt_shift(conds)[0]


if __name__ == "__main__":
    print("== counting conditions ==")
    ok = check_counting(2 ** 32)
    print("all counting conditions hold up to 2^32:", ok)
    print("== with 13 added: (Q: first failing L, last failing L, number of failing L) ==")
    print(failing_lengths([2, 3, 5, 7, 11, 13]))
    print("== construction test ==")
    rng = random.Random(13)
    tests = 0
    for trial in range(3000):
        M = rng.choice([rng.randrange(4, 200), rng.randrange(200, 5000), rng.randrange(5000, 200000)])
        full = smooth_numbers(P, M)
        if rng.random() < 0.5:
            X = full
        else:
            X = rng.sample(full, rng.randrange(1, len(full) + 1))
        Mx = max(X)
        n = Mx if rng.random() < 0.8 else Mx + rng.randrange(0, 50)
        x = rng.choice([0, rng.randrange(10 ** 6), random_shift(min(Mx, 400), rng), nasty_shift(Mx, rng)])
        mu = build(X, x + 1, n, 0)
        verify(X, x + 1, n, mu)
        tests += 1
    print("construction verified exactly on", tests, "instances")
