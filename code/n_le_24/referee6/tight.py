# Referee 6: explicit construction of the tight configurations of Step 4 (eps=10) and Step 6 (r=7, r=11),
# exhaustive in the window position for small parameters.
# For a structure "H = multiples of h1 or h2 in I, with prescribed counts" we determine EVERY k <= M for which
# some window with that structure has N(k) subset H  (enumerating x modulo lcm(h1, h2, k)).
import sys, time
from math import gcd
import numpy as np

def lcm(*a):
    l = 1
    for v in a:
        l = l * v // gcd(l, v)
    return l

def pfs(k):
    out = []
    p = 2
    while p * p <= k:
        if k % p == 0:
            out.append(p)
            while k % p == 0:
                k //= p
        p += 1
    if k > 1:
        out.append(k)
    return out

def cnt(xs, M, m):
    return (xs + M) // m - xs // m

def outside(xs, M, d, h1, h2):
    """number of multiples of d in (x, x+M] that are multiples of neither h1 nor h2"""
    return cnt(xs, M, d) - cnt(xs, M, lcm(d, h1)) - cnt(xs, M, lcm(d, h2)) + cnt(xs, M, lcm(d, h1, h2))

def closable(M, h1, h2, struct):
    """all k in [2, M] such that some x has struct(x) and N(k) subset (h1 Z u h2 Z) n I."""
    L0 = lcm(h1, h2)
    # per-facet feasibility first
    feas = {}
    for d in range(1, M // 2 + 1):
        xs = np.arange(lcm(L0, d), dtype=np.int64)
        ok = struct(xs, M) & (outside(xs, M, d, h1, h2) == 0)
        feas[d] = bool(ok.any())
    res = []
    for k in range(2, M + 1):
        fac = [k // p for p in pfs(k)]
        if not all(feas.get(d, False) for d in fac):
            continue
        xs = np.arange(lcm(L0, k), dtype=np.int64)
        ok = struct(xs, M)
        for d in fac:
            ok &= (outside(xs, M, d, h1, h2) == 0)
        if ok.any():
            res.append(k)
    return res

t0 = time.time()
# ---------------- Step 6, r = 11 ----------------
print("Step 6 (r=11): delta=11u, N=13, E = A(13u) minus L with 10 elements (h=23).  Closable k:")
for u in (1, 2, 3):
    h1, h2 = 11 * u, 13 * u
    allk = set()
    nstruct = 0
    for M in range(143 * u, 154 * u):
        def struct(xs, M, h1=h1, h2=h2, u=u):
            return (cnt(xs, M, h1) == 13) & (cnt(xs, M, h2) - cnt(xs, M, 143 * u) == 10)
        xs = np.arange(143 * u, dtype=np.int64)
        nstruct += int(struct(xs, M).sum())
        ks = closable(M, h1, h2, struct)
        allk |= set(ks)
    print("  u=%d: structured (M, x mod 143u) pairs: %d ; closable k = %s ; allowed by the proof: %s ; subset: %s"
          % (u, nstruct, sorted(allk), [121 * u, 128 * u, 143 * u], allk <= {121 * u, 128 * u, 143 * u}), flush=True)

# scale-free minimal sizes used in Step 6
best11 = min(int((cnt(np.arange(143), M, 11) + cnt(np.arange(143), M, 13) - cnt(np.arange(143), M, 143))[cnt(np.arange(143), M, 11) == 13].min())
             for M in range(143, 154) if (cnt(np.arange(143), M, 11) == 13).any())
print("  min |A(11) u A(13)| over windows with exactly 13 multiples of 11 and M>=143:", best11)
xs = np.arange(1001, dtype=np.int64)
best7 = 10 ** 9
for M in range(91, 98):
    m = cnt(xs, M, 7) == 13
    if m.any():
        un = (cnt(xs, M, 7) + cnt(xs, M, 11) + cnt(xs, M, 13) - cnt(xs, M, 77) - cnt(xs, M, 91) - cnt(xs, M, 143) + cnt(xs, M, 1001))
        best7 = min(best7, int(un[m].min()))
print("Step 6 (r=7): min |A(7) u A(11) u A(13)| over windows with exactly 13 multiples of 7 and M>=91 (scaled u=1):", best7)
# same with u>1 un-scaled, to make sure scaling is harmless
for u in (2, 3, 5):
    xs = np.arange(1001 * u, dtype=np.int64)
    b = 10 ** 9
    for M in range(91 * u, 98 * u):
        m = cnt(xs, M, 7 * u) == 13
        if m.any():
            un = (cnt(xs, M, 7 * u) + cnt(xs, M, 11 * u) + cnt(xs, M, 13 * u) - cnt(xs, M, 77 * u) - cnt(xs, M, 91 * u)
                  - cnt(xs, M, 143 * u) + cnt(xs, M, 1001 * u))
            b = min(b, int(un[m].min()))
    print("   u=%d: min union = %d" % (u, b))

# ---------------- Step 4, eps = 10 ----------------
print("Step 4 (eps=10): delta = 13D, N=13, E = A(d1) minus L (10 elements), |A(d1)|=11, 11 d1 <= M < 12 d1.")
def smooth11(n):
    for p in (2, 3, 5, 7, 11):
        while n % p == 0:
            n //= p
    return n == 1
for delta in (13, 26):
    worst = 0
    worst_info = None
    okall = True
    for M in range(13 * delta, 14 * delta):
        for d1 in range(M // 12 + 1, M // 11 + 1):
            if not smooth11(d1):
                continue
            def struct(xs, M, delta=delta, d1=d1):
                return (cnt(xs, M, delta) == 13) & (cnt(xs, M, d1) == 11) & (cnt(xs, M, lcm(d1, delta)) == 1)
            xs = np.arange(lcm(delta, d1), dtype=np.int64)
            if not struct(xs, M).any():
                continue
            ks = closable(M, delta, d1, struct)
            Y = [k for k in ks if smooth11(k)]
            # the explicit list of the proof
            allowed = set()
            a = 1
            while a <= M:
                if a > M / 6:
                    allowed.add(a)
                a *= 2
            for aa in (3, 5, 7):
                if (3 * aa * d1) % 2 == 0:
                    allowed.add(3 * aa * d1 // 2)
            for b, ps in ((1, (3, 5, 7, 11)), (2, (3, 5)), (3, (3,))):
                for p in ps:
                    allowed.add(p * b * d1)
            if not set(Y) <= allowed:
                okall = False
                print("   NOT IN PROOF'S LIST: delta=%d M=%d d1=%d Y=%s extra=%s" % (delta, M, d1, Y, sorted(set(Y) - allowed)))
            if len(Y) > worst:
                worst, worst_info = len(Y), (M, d1, Y, [k for k in ks if not smooth11(k)])
    print("  delta=%d: max #closable 11-smooth y = %d (proof's bound 13; a violator needs 23) at (M, d1, Y, non-smooth closable) = %s ; all inside the proof's list: %s"
          % (delta, worst, worst_info, okall), flush=True)
print("time %.1f" % (time.time() - t0))
