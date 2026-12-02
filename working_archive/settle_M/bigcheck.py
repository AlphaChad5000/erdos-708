# Independent check of the uint64 counting near 1e19: pure-Python exact count of S-smooth numbers <= x
# (recursion over exponents, Python big ints, no numpy) vs the meet-in-the-middle counter.
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from functools import lru_cache
from centred_psi import PsiCounter
from sympy import primerange
def pure(x, primes):
    @lru_cache(maxsize=None)
    def rec(x, k):          # count n <= x with prime factors among primes[:k]
        if k == 0: return 1
        q = primes[k-1]; tot = 0; y = x
        while y >= 1:
            tot += rec(y, k-1); y //= q
        return tot
    return rec(x, len(primes))
random.seed(1)
ok = True
for p in (14, 18, 24):          # primes below p: up to 13, 17, 23
    primes = list(primerange(2, p))
    xs = [10**19, 10**19 - 1, 5*10**18 - 1, 18446744073709551615, (1 << 63) + 12345, 7374631268436578] + [random.randint(10**18, 10**19) for _ in range(4)]
    for k1 in (2, len(primes)//2, len(primes)-1):
        c = PsiCounter(p, max(xs), k1=k1, verbose=False)
        for x in xs:
            a, b = c.psi(x), pure(x, tuple(primes))
            if a != b: ok = False; print("MISMATCH", p, k1, x, a, b)
    print(f"primes < {p}: checked {len(xs)} values near 1e19 with 3 splits", flush=True)
print("uint64 counting near 1e19: OK" if ok else "uint64 counting: FAILED")
