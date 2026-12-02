# Numerical claims in the Remarks and in the closing paragraphs.
from fractions import Fraction
from math import exp, log
from lib9 import primes_upto, cond_a, cond_b

pr = primes_upto(2000000)
s = sum(Fraction(1, p) for p in pr if 3 <= p <= 23)
print('sum 1/p, 3<=p<=23 =', float(s), ' <=1:', s <= 1)
print('  with 29 added:', float(s + Fraction(1, 29)))
print('(a) for all primes <=23:', cond_a([p for p in pr if p <= 23]), ' for all primes <=29:', cond_a([p for p in pr if p <= 29]))

# max of n_q/q over sets of primes >= 11 : n_q <= pi(q) - 5
best = (0, None)
for i, q in enumerate(pr):
    if q >= 11:
        v = Fraction(i - 4, q)       # i = pi(q)-1 ; number of primes in [11,q) is i-4
        if v > best[0]:
            best = (v, q)
print('max (pi(q)-5)/q over primes 11<=q<=2e6:', float(best[0]), 'at q =', best[1], ' fraction', best[0])
print('  (beyond 2e6: pi(q)/q < 1.25506/ln q < 0.087)')
print('  => with n_q/q <= %.5f, (b) is implied by lambda <= (3/2)(1-max) = %.5f' % (float(best[0]), 1.5 * (1 - float(best[0]))))


def last_ok_b(a, limit=2000000):
    """consecutive primes from a: largest b such that primes in [a,b] satisfy (b) (float scan)."""
    lam = 0.0
    runmin = float('inf')
    last = None
    cand = [p for p in pr if a <= p <= limit]
    for i, q in enumerate(cand):
        lam += 1.0 / q
        tau = 1.5 * (1 - i / q) + 1.0 / q       # (b) at q  <=>  lam <= tau
        if tau < runmin:
            runmin = tau; arg = q
        if lam > runmin:
            return last, (q, lam, runmin, arg)
        last = (q, lam, runmin, arg)
    return last, None


def last_ok_a(a, limit=2000000):
    cand = [p for p in pr if a <= p <= limit]
    s = 0.0; last = None
    for q in cand[1:]:
        s += 1.0 / q
        if s > 1:
            return last, (q, s)
        last = (q, s)
    return last, None


for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 37, 53, 101, 211, 503, 1009):
    lb, fb = last_ok_b(a)
    la, fa = last_ok_a(a)
    print('consecutive primes from %d: (b) holds up to b=%s (lambda=%.5f, binding q=%s); first failing b=%s | (a) holds up to b=%s (lambda-1/p1=%.5f)'
          % (a, lb[0] if lb else None, lb[1] if lb else 0, lb[3] if lb else None, fb[0] if fb else None,
             la[0] if la else None, la[1] if la else 0))

# exact check at the claimed boundary for a = 11
for b in (3229, 3251, 3253, 3257):
    P = [p for p in pr if 11 <= p <= b]
    lam = sum(Fraction(1, p) for p in P)
    worst = max((Fraction(2, 3) * (lam - Fraction(1, r)) + Fraction(i, r), r) for i, r in enumerate(P))
    print('  exact: primes 11..%d  |P|=%d lambda=%.6f  max_q[(2/3)(lam-1/q)+n_q/q]=%.8f at q=%d  -> (b) %s'
          % (b, len(P), float(lam), float(worst[0]), worst[1], worst[0] <= 1))

# Poisson model numbers
f = lambda x: exp(x) - 2 - x
lo, hi = 1.0, 1.3
for _ in range(60):
    mid = (lo + hi) / 2
    if f(mid) > 0: hi = mid
    else: lo = mid
print('Poisson: P(X>=2) >= P(X=0) iff lambda >=', lo)
g = lambda x: -x * x / 2 + 2 * x - 2 + 2 * exp(-x)   # E[C(t,2) - (t-1)(t-2); t>=1]
lo, hi = 2.0, 3.0
for _ in range(60):
    mid = (lo + hi) / 2
    if g(mid) > 0: lo = mid
    else: hi = mid
print('Poisson: E[(t-1)(4-t)/2 ; t>=1] >= 0 iff lambda <=', lo)
