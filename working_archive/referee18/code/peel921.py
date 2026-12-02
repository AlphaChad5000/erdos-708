"""Check the structural claims of Proposition 9.21 / Lemma 9.20 on random up-sets and windows:
n = smallest element of U (by size), r0 = least prime factor, R = {n s : 1 <= s <= r0}:
  R inside U; no element of U outside R divides an element of R; U \\ R an up-set;
  D(U) - D(U \\ R) = #{j in J/n : m_p(j) <= r0} - #{t <= L/n : t not p-smooth, m_p(t) <= r0}.
Also records how often the bracket (condition (P)) is negative -- the paper does not claim (P) in general.
Also checks Lemma 9.20 directly: for window elements b = n j with m_p(j) <= r0 and every p-smooth M > n
dividing b, n | M and M/n | m_p(j)."""
import sys, time, random
from collections import Counter
from common import primes_below, smooth_part
from peel import smooth_list, divisors_smooth, random_gens

rnd = random.Random(31)
t0 = time.time()
st = Counter()
lem = 0
while time.time() - t0 < float(sys.argv[1] if len(sys.argv) > 1 else 120):
    p = rnd.choice([5, 7, 11, 13, 17])
    pr = primes_below(p)
    L = rnd.randint(1, 1500)
    a = rnd.randint(1, 8000)
    X = a + L - 1
    sm = smooth_list(pr, X)
    cntJ = Counter(smooth_part(b, pr) for b in range(a, a + L))
    cntS = Counter()
    for u in range(1, L + 1):
        m = smooth_part(u, pr)
        if u // m > 1:
            cntS[m] += 1
    gens = [g for g in random_gens(rnd, pr, X) if g != 1] or [2]
    U = {x for x in sm if any(x % g == 0 for g in gens)}
    D = lambda V: sum(cntJ[h] - cntS[h] for h in V)
    D0 = D(U)
    tot = 0
    while U and 1 not in U:
        n = min(U)
        r0 = min(q for q in pr if n % q == 0)
        R = {n * s for s in range(1, r0 + 1) if n * s <= X}
        assert R <= U
        for r in R:
            for d in divisors_smooth(r, pr):
                assert not (d in U and d not in R), (n, r, d)
        Un = U - R
        for x in Un:
            for q in pr:
                if x * q <= X:
                    assert x * q in Un
        blk = D(U) - D(Un)
        lo, hi = -(-a // n), X // n
        lhs = sum(1 for j in range(lo, hi + 1) if smooth_part(j, pr) <= r0)
        rhs = sum(1 for t in range(1, L // n + 1) if smooth_part(t, pr) != t and smooth_part(t, pr) <= r0)
        assert blk == lhs - rhs, (blk, lhs, rhs)
        st["blocks"] += 1
        st["P_negative"] += (lhs - rhs < 0)
        tot += blk
        # Lemma 9.20 on the window elements b = n j with m_p(j) <= r0
        for j in range(lo, hi + 1):
            mj = smooth_part(j, pr)
            if mj <= r0:
                b = n * j
                for M in divisors_smooth(smooth_part(b, pr), pr):
                    if M > n:
                        assert M % n == 0 and mj % (M // n) == 0, (n, j, M)
                        lem += 1
        U = Un
    if 1 in U:
        tot += D(U)
    assert tot == D0
    st["upsets"] += 1
msg = (f"Prop 9.21 peeling: {st['upsets']} random up-sets, {st['blocks']} blocks, all structural assertions and the "
       f"block identity hold; blocks with (P) violated (bracket < 0): {st['P_negative']} (9.21 is conditional on (P)); "
       f"Lemma 9.20 instances checked: {lem}; time {time.time()-t0:.0f}s")
print(msg)
open("../logs/peel921.log", "w").write(msg + "\n")
