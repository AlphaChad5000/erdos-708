"""(c) Direct test of Statement (M) on random and adversarial windows for larger L, by exact max-flow.

Sources u <= L with P+(u) >= p are grouped by class m = m_p(u) (demand = number of such u);
window elements b are grouped by h = m_p(b) (supply = number of such b); class m -> group h iff m | h.
All sources can be matched iff max-flow = number of sources (scipy maximum_flow, Dinic).
"""
import sys, time, random, math
from collections import Counter
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow
from common import primes_below, smooth_part, prod, free_indicator, not_p_smooth_indicator


def divisors_smooth(h, primes):
    ds = [1]
    for q in primes:
        e = 0
        x = h
        while x % q == 0:
            x //= q
            e += 1
        if e:
            ds = [d * q ** i for d in ds for i in range(e + 1)]
    return ds


_class_cache = {}


def source_classes(p, L):
    key = (p, L)
    if key in _class_cache:
        return _class_cache[key]
    pr = primes_below(p)
    c = Counter()
    for u in range(p, L + 1):
        m = smooth_part(u, pr)
        if u // m > 1:
            c[m] += 1
    _class_cache.clear()
    _class_cache[key] = c
    return c


def check_window(p, L, a, NEG=False):
    """True iff all sources u<=L (P+(u)>=p) can be matched into [a, a+L-1] with m_p(u) | image.
    Returns (ok, n_sources, flow)."""
    pr = primes_below(p)
    cl = source_classes(p, L)
    if NEG:  # negative control: also smooth u >= 2 are sources
        cl = Counter(cl)
        for u in range(2, L + 1):
            if smooth_part(u, pr) == u:
                cl[u] += 1
    if not cl:
        return True, 0, 0
    groups = Counter(smooth_part(b, pr) for b in range(a, a + L))
    ms = list(cl)
    idx = {m: i for i, m in enumerate(ms)}
    K = len(ms)
    hs = list(groups)
    H = len(hs)
    s = K + H
    t = K + H + 1
    rows, cols, caps = [], [], []
    tot = sum(cl.values())
    for i, m in enumerate(ms):
        rows.append(s); cols.append(i); caps.append(cl[m])
    for j, h in enumerate(hs):
        rows.append(K + j); cols.append(t); caps.append(groups[h])
        for d in divisors_smooth(h, pr):
            if d in idx:
                rows.append(idx[d]); cols.append(K + j); caps.append(tot)
    G = csr_matrix((np.array(caps, dtype=np.int64).astype(np.int32), (rows, cols)), shape=(K + H + 2, K + H + 2))
    f = maximum_flow(G, s, t, method="dinic").flow_value
    return f == tot, tot, f


def worst_starts(S, P, l):
    """all residues a mod P such that [a, a+l-1] has the minimum number of S-free integers"""
    f = free_indicator(S, 2 * P + l)
    pref = np.concatenate([[0], np.cumsum(f)])
    a = np.arange(P)
    c = pref[a + l] - pref[a]
    return np.nonzero(c == c.min())[0], int(c.min())


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 12345
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 600.0
    rnd = random.Random(seed)
    out = open(f"../logs/mcheck_random_seed{seed}.log", "w")

    def log(s):
        print(s, flush=True)
        out.write(s + "\n")
        out.flush()

    t0 = time.time()
    nwin = Counter()
    nfail = Counter()
    maxL = Counter()

    def run(p, L, a, tag):
        ok, tot, f = check_window(p, L, a)
        nwin[(p, tag)] += 1
        maxL[(p, tag)] = max(maxL[(p, tag)], L)
        if not ok:
            nfail[(p, tag)] += 1
            log(f"FAILURE p={p} L={L} a={a} sources={tot} flow={f} tag={tag}")

    # 0. negative control: the 'all u>=2 are sources' variant must fail somewhere
    negf = 0
    for trial in range(200):
        p = rnd.choice([5, 7, 11, 13, 17])
        L = rnd.randint(50, 400)
        a = rnd.randint(1, 10 ** 9)
        ok, tot, f = check_window(p, L, a, NEG=True)
        negf += (not ok)
    log(f"negative control (smooth u>=2 also sources): {negf}/200 random windows correctly reported infeasible")

    # 1. adversarial: windows centred on / ending at / starting after highly divisible numbers
    Ns = []
    for k in range(10, 60, 3):
        Ns.append(math.lcm(*range(1, k)))
    for e in range(10, 50, 4):
        Ns += [2 ** e, 3 ** (e // 2), 2 ** e * 3 ** (e // 3), (2 * 3 * 5 * 7 * 11 * 13) ** (e // 8 + 1)]
    Ns = [N for N in Ns if N < 10 ** 30]
    hd = [(p, N) for p in (2, 3, 5, 7, 11, 13, 17) for N in Ns]
    rnd.shuffle(hd)
    for (p, N) in hd:
        if time.time() - t0 > budget * 0.3:
            break
        for L in (rnd.randint(50, 1500), rnd.randint(1500, 6000)):
            for a in (N - L // 2, N - L + 1, N - L // 3, N - rnd.randint(0, L - 1)):
                if a >= 1:
                    run(p, L, a, "highly-divisible")
    log(f"[{time.time()-t0:.0f}s] highly-divisible windows done")

    # 2. adversarial, block-targeted: for the decreasing order and each S_i, n with last prime pi_i,
    #    put J/n onto a worst window K (minimum number of S-free integers), ell where (R_S) is tight-ish
    for p in (13, 17):
        order = sorted(primes_below(p), reverse=True)
        T_all = primes_below(p)
        for i in range(1, len(order)):
            S = order[:i]
            P = prod(S)
            q0 = order[i]
            # n's whose prime factor coming last in the order is q0: n = q0 * x, x built from order[:i+1]
            earlier = order[:i + 1]
            ns = sorted({q0 * x for x in range(1, 400) if smooth_ok(x, earlier)})
            fl = free_indicator(S, P + 1)
            nps = not_p_smooth_indicator(p, P + 1)
            Ncum = np.cumsum(fl & nps)
            cand = []
            for l in range(1, min(P, 4000)):
                ws, z = worst_starts(S, P, l) if P <= 20000 else (None, None)
                if ws is None:
                    break
                slack = z - int(Ncum[l])
                if slack <= 1:
                    cand.append((l, ws, slack))
            log(f"p={p} S={S} q0={q0}: {len(cand)} ell values with slack<=1 (ell<{min(P,4000)}); n in {ns[:8]}")
            for (l, ws, slack) in cand[:60]:
                nsl = [n for n in ns if n * l <= 12000]
                nsl = nsl[:3] + rnd.sample(nsl[3:], min(3, len(nsl[3:])))
                for n in nsl:
                    for _ in range(2):
                        a_res = int(rnd.choice(ws))
                        k0 = a_res + P * rnd.randint(1, 10 ** 6)
                        e = rnd.randint(0, n - 1)
                        L = n * l + rnd.randint(0, e)
                        a = n * k0 - e
                        if a >= 1:
                            run(p, L, a, f"block-targeted")
            if time.time() - t0 > budget * 0.65:
                break
    log(f"[{time.time()-t0:.0f}s] block-targeted windows done")

    # 3. random windows
    while time.time() - t0 < budget:
        p = rnd.choice([2, 3, 5, 7, 11, 13, 17, 13, 17])
        L = int(math.exp(rnd.uniform(math.log(20), math.log(12000))))
        a = rnd.choice([rnd.randint(1, 10 ** 6), rnd.randint(1, 10 ** 12), rnd.randint(1, 10 ** 18)])
        run(p, L, a, "random")
    for key in sorted(nwin):
        log(f"p={key[0]} {key[1]}: windows={nwin[key]} max L={maxL[key]} failures={nfail[key]}")
    log(f"TOTAL windows={sum(nwin.values())} failures={sum(nfail.values())} time={time.time()-t0:.0f}s")


def smooth_ok(x, allowed):
    for r in allowed:
        while x % r == 0:
            x //= r
    return x == 1


if __name__ == "__main__":
    main()
