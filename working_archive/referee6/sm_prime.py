# Referee 6: own implementation of the construction in the proof of Lemma Sm'
# Tests: (1) if (dagger) holds for every critical c the construction must succeed and be valid;
#        (2) (H_i) is inherited by every sub-instance (asserted inside the recursion);
#        (3) when the construction fails, (dagger) must have been violated.
import sys, random, time
from math import gcd

P = [2, 3, 5, 7, 11, 13]
Q = [1, 2, 6, 30, 210, 2310, 30030]
PRIMES = set(P)

def pplus(k):
    for p in reversed(P):
        if k % p == 0:
            return p
    raise ValueError(k)

def is_smooth(k):
    for p in P:
        while k % p == 0:
            k //= p
    return k == 1

def adjacent(k, b):
    q = k // gcd(k, b)
    return q == 1 or q in (2, 3, 5, 7, 11, 13)   # k is 13-smooth

def count_mult(c, lo, hi):
    return hi // c - (lo - 1) // c

def dagger_holds(X, lo, hi):
    """(dagger) for every critical c (statement of the Lemma). Returns (ok, list of (c, lhs, rhs))."""
    Xs = set(X)
    info = []
    ok = True
    for k in X:
        if k % 13:
            continue
        c = k // 13
        if c < 2 or count_mult(c, lo, hi) != 13:
            continue
        r = pplus(c)
        if r not in (7, 11, 13):
            continue
        lhs = sum(1 for q in (7, 11, 13) if q >= r and q * c in Xs)
        jlo = -((-lo) // c)
        jhi = hi // c
        assert jhi - jlo + 1 == 13
        below = [p for p in P if p < r]
        rhs = sum(1 for j in range(jlo, jhi + 1) if all(j % p for p in below))
        info.append((c, r, lhs, rhs))
        if lhs > rhs:
            ok = False
    return ok, info

def H_holds(i, X, lo, hi):
    """Hypothesis (H_i) of the proof, literally."""
    Xs = set(X)
    for k in X:
        if k % 13:
            continue
        c = k // 13
        if count_mult(c, lo, hi) != 13:
            continue
        l = i if c == 1 else P.index(pplus(c))
        lhs = sum(1 for q in P if q >= P[l] and q * c in Xs)
        jlo = -((-lo) // c)
        jhi = hi // c
        rhs = sum(1 for j in range(jlo, jhi + 1) if gcd(j, Q[l]) == 1)
        if lhs > rhs:
            return False
    return True

class Fail(Exception):
    pass

STAT = {"inherit_checks": 0}

def construct(i, X, lo, hi, check_H, rng):
    """S_i' construction. W = [lo, hi]. Returns dict k -> mu(k)."""
    if not X:
        return {}
    if i == 6:
        raise AssertionError("nonempty X at level 6")
    assert hi - lo + 1 >= max(X)
    if check_H:
        STAT["inherit_checks"] += 1
        assert H_holds(i, X, lo, hi), ("H_i not inherited", i, sorted(X), lo, hi)
    p = P[i]
    X1 = [k for k in X if k % p == 0 and k != p]
    X3 = [k for k in X if k in PRIMES]
    X2 = [k for k in X if k % p != 0 and k not in PRIMES]
    assert len(X1) + len(X2) + len(X3) == len(X)
    mu = {}
    if X1:
        nu = construct(i, [k // p for k in X1], -((-lo) // p), hi // p, check_H, rng)
        for k in X1:
            mu[k] = p * nu[k // p]
    if X2:
        mu2 = construct(i + 1, X2, lo, hi, check_H, rng)
        mu.update(mu2)
    used = set(mu.values())
    assert len(used) == len(mu)
    for v in used:
        assert gcd(v, Q[i]) == 1
    if X3:
        # any unused elements of W coprime to Q_i; vary the scan direction to stress the proof
        need = list(X3)
        rng.shuffle(need)
        if rng.random() < 0.5:
            b, step = lo, 1
        else:
            b, step = hi, -1
        while need and lo <= b <= hi:
            if gcd(b, Q[i]) == 1 and b not in used:
                mu[need.pop()] = b
                used.add(b)
            b += step
        if need:
            raise Fail((i, sorted(X), lo, hi))
    return mu

def verify(X, lo, hi, mu):
    assert set(mu.keys()) == set(X)
    vals = list(mu.values())
    assert len(set(vals)) == len(vals), "not injective"
    for k, b in mu.items():
        assert lo <= b <= hi
        assert adjacent(k, b), (k, b)
        assert b % (k // pplus(k)) == 0, ("top facet", k, b)

def smooth_upto(B):
    return [k for k in range(2, B + 1) if is_smooth(k)]

def big_smooth(B):
    out = [1]
    for p in P:
        new = []
        for v in out:
            w = v
            while w <= B:
                new.append(w)
                w *= p
        out = new
    out.remove(1)
    return sorted(out)

counts = {"ok_success": 0, "viol_success": 0, "viol_fail": 0, "with_critical": 0, "total": 0}
viol_fail_examples = []

def run_instance(X, lo, hi, rng):
    counts["total"] += 1
    ok, info = dagger_holds(X, lo, hi)
    if info:
        counts["with_critical"] += 1
    try:
        mu = construct(0, list(X), lo, hi, ok, rng)
    except Fail as e:
        if ok:
            print("COUNTEREXAMPLE to Lemma Sm': dagger holds but construction fails", sorted(X), lo, hi, e)
            sys.exit(1)
        counts["viol_fail"] += 1
        if len(viol_fail_examples) < 5:
            viol_fail_examples.append((sorted(X)[:8], len(X), lo, hi, info))
        return
    verify(X, lo, hi, mu)
    if ok:
        counts["ok_success"] += 1
    else:
        counts["viol_success"] += 1

def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 12345
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 200.0
    rng = random.Random(seed)
    t0 = time.time()
    SM_SMALL = smooth_upto(4000)
    SM_BIG = big_smooth(3 * 10 ** 6)
    # ---- (A) generic random instances
    nA = 0
    while time.time() - t0 < budget * 0.25:
        B = rng.choice([rng.randint(4, 200), rng.randint(4, 4000), rng.randint(4000, 300000), rng.randint(300000, 3 * 10 ** 6)])
        pool = [k for k in (SM_SMALL if B <= 4000 else SM_BIG) if k <= B]
        if not pool:
            continue
        mode = rng.random()
        if mode < 0.4:
            X = pool
        else:
            X = [k for k in pool if rng.random() < rng.choice([0.2, 0.5, 0.9])]
        if not X:
            continue
        size = max(X) + rng.choice([0, 0, 0, 1, rng.randint(0, 20), rng.randint(0, max(X))])
        pos = rng.random()
        if pos < 0.2:
            lo = 1
        elif pos < 0.5:
            lo = rng.randint(1, 10 ** 12)
        else:
            base = rng.choice([2310, 30030, 2 ** 20 * 3 ** 8 * 5 ** 4 * 7 ** 3 * 11 ** 2 * 13 ** 2, 210, 30]) * rng.randint(1, 10 ** 6)
            lo = max(1, base + rng.randint(-size, 3))
        run_instance(X, lo, lo + size - 1, rng)
        nA += 1
    cA = dict(counts)
    print("(A) generic:", nA, cA, flush=True)
    # ---- (B) windows built to make a chosen c critical
    cands = [c for c in big_smooth(40000) if pplus(c) >= 7]
    nB = 0
    while time.time() - t0 < budget:
        c = rng.choice(cands) if rng.random() < 0.6 else rng.choice(cands[:40])
        r = pplus(c)
        size = rng.randint(13 * c, 14 * c - 1)
        # cofactor block j0..j0+12
        style = rng.random()
        if style < 0.35:
            j0 = rng.choice([114, 2310 - 126]) + 2310 * rng.randint(0, 10 ** 6)       # none coprime to 2310
        elif style < 0.6:
            # blocks with few coprime to 210 / 30: centred on a multiple of 210 or 30
            j0 = rng.choice([210, 30, 2310, 6]) * rng.randint(1, 10 ** 6) - rng.randint(4, 8)
        elif style < 0.8:
            j0 = rng.randint(1, 5000)
        else:
            j0 = rng.randint(1, 10 ** 9)
        j0 = max(j0, 1)
        # lo in ((j0-1)c, j0 c], hi = lo+size-1 in [(j0+12)c, (j0+13)c)
        lo_min = max((j0 - 1) * c + 1, (j0 + 12) * c - size + 1, 1)
        lo_max = min(j0 * c, (j0 + 13) * c - size)
        if lo_min > lo_max:
            continue
        lo = rng.randint(lo_min, lo_max)
        hi = lo + size - 1
        assert count_mult(c, lo, hi) == 13
        pool = [k for k in SM_BIG if k <= size]
        dens = rng.choice([0.0, 0.02, 0.3, 0.8, 1.0])
        X = set(k for k in pool if rng.random() < dens)
        X.add(13 * c)
        for q in (7, 11):
            if q >= r and rng.random() < 0.6:
                X.add(q * c)
            elif q >= r:
                X.discard(q * c)
        # sometimes add other multiples 13c' with their own critical structure
        run_instance(sorted(X), lo, hi, rng)
        nB += 1
    print("(B) critical-window instances:", nB)
    print("totals:", counts)
    print("inheritance checks of (H_i) at sub-instances (all passed):", STAT["inherit_checks"])
    print("examples where dagger is violated and the construction fails:")
    for e in viol_fail_examples:
        print("   ", e)
    print("time", round(time.time() - t0, 1))

if __name__ == "__main__":
    main()
