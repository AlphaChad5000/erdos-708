"""(d) Carry out the peeling of Proposition 9.23 step by step on random up-sets and windows.

At each step: n = first element of U (order pi, exponent vectors compared lexicographically), q0 = prime
of n coming last in pi, S = primes before q0, C = p-smooth s with primes at or after q0, R = n*C (<= max J).
Checks:
  (i)   no proper divisor of n lies in U (n is a minimal element / generator) and n <= max J;
  (ii)  R is contained in U;
  (iii) no element of U outside R divides an element of R;
  (iv)  U \\ R is an up-set (inside [1, max J]);
  (v)   D(U) - D(U \\ R)  ==  #{j in J/n free of S} - #{t <= floor(L/n) free of S, t not p-smooth};
  (vi)  the block is >= 0 (expected for the decreasing order; negative blocks are expected for the
        increasing order with p = 13 -- negative control);
  (vii) D(U_0) == sum of blocks (+ Psi_p(L) if 1 in U).
"""
import sys, time, random, math
from collections import Counter
from common import primes_below, smooth_part


def smooth_list(primes, X):
    res = [1]
    for q in primes:
        new = []
        for x in res:
            y = x
            while y <= X:
                new.append(y)
                y *= q
        res = new
    return sorted(res)


def vq(n, q):
    e = 0
    while n % q == 0:
        n //= q
        e += 1
    return e


def divisors_smooth(h, primes):
    ds = [1]
    for q in primes:
        e = vq(h, q)
        if e:
            ds = [d * q ** i for d in ds for i in range(e + 1)]
    return ds


def free_of(x, S):
    return all(x % q for q in S)


def peel(p, order, L, a, gens, stats, strict_nonneg):
    pr = primes_below(p)
    X = a + L - 1
    sm = smooth_list(pr, X)
    cntJ = Counter(smooth_part(b, pr) for b in range(a, a + L))
    cntS = Counter()
    for u in range(1, L + 1):
        m = smooth_part(u, pr)
        if u // m > 1:
            cntS[m] += 1
    psi = sum(1 for u in range(1, L + 1) if smooth_part(u, pr) == u)
    U = {x for x in sm if any(x % g == 0 for g in gens)}

    def D(V):
        return sum(cntJ[h] for h in V) - sum(cntS[h] for h in V)

    D0 = D(U)
    blocks = []
    pos = {q: i for i, q in enumerate(order)}
    while U:
        if 1 in U:
            assert D(U) == psi, "1 in U case"
            blocks.append(("one", psi))
            break
        n = min(U, key=lambda x: tuple(vq(x, q) for q in order))
        # (i)
        assert n <= X
        for d in divisors_smooth(n, pr):
            if d != n:
                assert d not in U, ("proper divisor of first element in U", n, d)
        q0 = max((q for q in pr if n % q == 0), key=lambda q: pos[q])
        i = pos[q0]
        S = order[:i]
        later = order[i:]
        R = set()
        for x in sm:
            if x % n == 0:
                s = x // n
                y = s
                for q in later:
                    while y % q == 0:
                        y //= q
                if y == 1:
                    R.add(x)
        # (ii)
        assert R <= U, "R not inside U"
        # (iii)
        for r in R:
            for d in divisors_smooth(r, pr):
                if d in U and d not in R:
                    raise AssertionError(("element of U outside R divides element of R", n, r, d))
        Unew = U - R
        # (iv)
        for x in Unew:
            for q in pr:
                if x * q <= X:
                    assert x * q in Unew, "U\\R not an up-set"
        blk = D(U) - D(Unew)
        lo = -(-a // n)
        hi = X // n
        zj = sum(1 for j in range(lo, hi + 1) if free_of(j, S))
        ell = L // n
        nt = sum(1 for t in range(1, ell + 1) if free_of(t, S) and smooth_part(t, pr) != t)
        formula = zj - nt
        # (v)
        assert blk == formula, ("block identity", n, blk, formula)
        blocks.append((n, blk))
        stats["blocks"] += 1
        if blk < 0:
            stats["negative"] += 1
            if len(stats["neg_examples"]) < 5:
                stats["neg_examples"].append((p, L, a, n, tuple(S), ell, zj, nt))
            if strict_nonneg:
                raise AssertionError(("negative block", p, L, a, n, S, blk))
        if blk == 0:
            stats["zero"] += 1
        U = Unew
    # (vii)
    total = sum(b for _, b in blocks)
    assert total == D0, ("sum of blocks", total, D0)
    stats["upsets"] += 1
    stats["D0_negative"] += (D0 < 0)
    return D0, blocks


def random_gens(rnd, pr, X):
    sm = smooth_list(pr, X)
    k = rnd.randint(1, 6)
    gens = []
    for _ in range(k):
        bound = int(math.exp(rnd.uniform(math.log(2), math.log(max(3, X)))))
        cands = [x for x in sm if 2 <= x <= bound]
        if cands:
            gens.append(rnd.choice(cands))
    if rnd.random() < 0.01:
        gens.append(1)
    return gens or [2]


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 600
    rnd = random.Random(seed)
    out = open(f"../logs/peel_seed{seed}.log", "w")

    def log(s):
        print(s, flush=True)
        out.write(s + "\n")
        out.flush()

    t0 = time.time()
    # negative control first: increasing order, p = 13, window J=[2200,2408], U generated by 11
    st = Counter(); st["neg_examples"] = []
    D0, blocks = peel(13, [2, 3, 5, 7, 11], 209, 2200, [11], st, strict_nonneg=False)
    log(f"NEG CONTROL increasing order p=13, L=209, J=[2200,2408], U=<11>: blocks={blocks[:6]}... "
        f"negative blocks={st['negative']} examples={st['neg_examples']} D(U)={D0}")
    st2 = Counter(); st2["neg_examples"] = []
    D0b, blocksb = peel(13, [11, 7, 5, 3, 2], 209, 2200, [11], st2, strict_nonneg=True)
    log(f"  same window/up-set with decreasing order: blocks={blocksb[:6]}... negative={st2['negative']} D(U)={D0b}")

    configs = []
    for p in (13, 17):
        configs.append((p, sorted(primes_below(p), reverse=True), True, "decreasing"))
    for p in (5, 7, 11):
        configs.append((p, primes_below(p), True, "increasing(Thm H)"))
    configs.append((13, primes_below(13), False, "increasing(NEG CONTROL)"))
    allstats = {c[3] + f" p={c[0]}": Counter() for c in configs}
    for k in allstats:
        allstats[k]["neg_examples"] = []
    it = 0
    while time.time() - t0 < budget:
        p, order, strict, name = configs[it % len(configs)]
        it += 1
        pr = primes_below(p)
        r = rnd.random()
        if r < 0.6:
            L = rnd.randint(1, 1500); a = rnd.randint(1, 6000)
        elif r < 0.9:
            L = rnd.randint(1, 3000); a = rnd.randint(1, 60000)
        else:
            L = rnd.randint(1, 2000); a = rnd.randint(1, 10 ** 6)
        gens = random_gens(rnd, pr, a + L - 1)
        st = allstats[name + f" p={p}"]
        peel(p, order, L, a, gens, st, strict_nonneg=strict)
    for k, st in allstats.items():
        log(f"{k}: up-sets={st['upsets']} blocks={st['blocks']} zero blocks={st['zero']} negative blocks={st['negative']}"
            f" D(U)<0 cases={st['D0_negative']} neg examples (p,L,a,n,S,ell,#free in J/n,#t)={st['neg_examples'][:3]}")
    log(f"all identity/structure assertions passed; time {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
