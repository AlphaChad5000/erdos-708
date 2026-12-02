"""t4_ex1.py -- test of statement (EX1*), the licence statement that drives the induction on p for (M2)
(Proposition B of NOTES.md, which is Proposition 9.19 of the note with (M) replaced by (M2)).

Fix consecutive primes q < p, a length l and a window K of l consecutive integers.  Classes: m = 1 and the primes
m = r < p.  Class m has c_m = Phi_p(floor(l/m)) - 1 sources (the u = m t <= l with t > 1 p-rough).
(EX1*): the sources can be sent injectively to hosts b in K with m | b, and every source whose host b has
p-smooth part n_b != m gets its own licence w: a p-smooth number w <= l with n_b | w and Omega_{<q}(w) <= 2
(prime factors below q counted with multiplicity), different sources getting different licences.
(EX1*=): the same with the licence w = n_b itself (so displaced hosts have distinct smooth parts).
For comparison (EX1) allows any p-smooth licence w <= l (the analogue of (EX) of the note for these classes).

By the exchange argument (own hosts first; see NOTES.md), the statement holds iff a maximum flow
  source -> class m (cap d_m = (c_m - A_m)^+) -> group n (m | n, n != m) -> group cap s_n -> licence w (n | w)
  -> sink (cap 1)
saturates the classes; A_n = #{b in K : n_b = n}, s_n = A_n - min(A_n, c_n) (c_n = 0 unless n is a class).
Windows: random starts, x = 0, x = -1 mod everything, and windows from a local search that maximises the total
deficit sum_m d_m.
Usage: python t4_ex1.py seed ntrials PMAX LMAX [workers]"""
import sys, random, time, math
import numpy as np
import networkx as nx
from multiprocessing import Pool
from m2lib import primes_upto


def prev_prime(p):
    q = p - 1
    while q > 1 and not all(q % d for d in range(2, int(q ** 0.5) + 1)):
        q -= 1
    return q


def rough_counts(p, N):
    """Phi_p(y) for y = 0..N (number of p-rough integers <= y, 1 included)"""
    a = np.ones(N + 1, dtype=np.int64)
    a[0] = 0
    for r in primes_upto(p - 1):
        a[r::r] = 0
    return np.cumsum(a)


def omega_lt(n, q, P):
    k = 0
    for r in P:
        if r >= q:
            break
        while n % r == 0:
            n //= r
            k += 1
    return k


def smooth_parts(x, l, P):
    """p-smooth part of x+i for i = 1..l, capped: returns list of ints, -1 if > l"""
    out = []
    for i in range(1, l + 1):
        b = x + i
        n = 1
        for r in P:
            while b % r == 0:
                b //= r
                n *= r
                if n > l:
                    break
            if n > l:
                break
        out.append(n if n <= l else -1)
    return out


def check(p, l, x, Phi, licset_cache):
    P = primes_upto(p - 1)
    q = prev_prime(p)
    ns = smooth_parts(x, l, P)
    # for hosts with smooth part > l (marked -1) we still need to know which classes they serve
    big_div = []
    for i, n in enumerate(ns):
        if n == -1:
            b = x + i + 1
            big_div.append(frozenset([1] + [r for r in P if b % r == 0]))
    cls = [1] + P
    c = {m: (int(Phi[l // m]) - 1 if l // m >= 1 else 0) for m in cls}
    A = {}
    for n in ns:
        if n != -1:
            A[n] = A.get(n, 0) + 1
    d = {m: max(0, c[m] - A.get(m, 0)) for m in cls}
    tot = sum(d.values())
    res = {"deficit": tot}
    if tot == 0:
        res.update(EX1=True, EX1s=True, EX1eq=True)
        return res
    s = {n: A[n] - min(A[n], c.get(n, 0)) for n in A}
    if l not in licset_cache:
        sm = [w for w in range(1, l + 1) if all(r < p for r in _factor(w))]
        licset_cache[l] = sm
    smooth = licset_cache[l]
    lic_star = [w for w in smooth if omega_lt(w, q, P) <= 2]
    results = {}
    for variant in ("EX1", "EX1s", "EX1eq"):
        G = nx.DiGraph()
        for m in cls:
            if d[m] > 0:
                G.add_edge("S", ("c", m), capacity=d[m])
                for n in s:
                    if s[n] > 0 and n != m and n % m == 0:
                        G.add_edge(("c", m), ("g", n), capacity=d[m])
        for n in s:
            if s[n] <= 0 or not G.has_node(("g", n)):
                continue
            G.add_edge(("g", n), ("h", n), capacity=s[n])
            if variant == "EX1eq":
                if omega_lt(n, q, P) <= 2:
                    G.add_edge(("h", n), "T", capacity=1)
            else:
                L = smooth if variant == "EX1" else lic_star
                for w in L:
                    if w % n == 0:
                        G.add_edge(("h", n), ("w", w), capacity=1)
                        G.add_edge(("w", w), "T", capacity=1)
        if "T" not in G:
            results[variant] = False
            continue
        val = nx.maximum_flow_value(G, "S", "T")
        results[variant] = (val == tot)
    # hosts with smooth part > l can serve as hosts but never get a licence: irrelevant for the flow
    res.update(results)
    return res


_fc = {}


def _factor(w):
    if w in _fc:
        return _fc[w]
    out = []
    n = w
    dd = 2
    while dd * dd <= n:
        while n % dd == 0:
            out.append(dd)
            n //= dd
        dd += 1
    if n > 1:
        out.append(n)
    _fc[w] = out
    return out


def hostile_x(p, l, rng, sweeps=4, mu=0.0):
    """local search over residues x mod r^E (r < p) maximising the total class deficit
    sum_m (c_m - A_m)^+ ; A_1 = #{elements with no prime factor < p}, A_r = #{elements with smooth part r}.
    Vectorised: for one prime r all residues are scored at once with bincounts."""
    P = primes_upto(p - 1)
    Phi = rough_counts(p, l)
    cls = [1] + P
    c = np.array([(int(Phi[l // m]) - 1 if l // m >= 1 else 0) for m in cls])
    E = {r: 1 if r * r > l else 2 for r in P}
    i = np.arange(1, l + 1, dtype=np.int64)
    res = {r: rng.randrange(r ** E[r]) for r in P}

    def vals(r, a):
        v = (a + i) % r == 0
        v = v.astype(np.int64)
        if E[r] == 2:
            v += ((a + i) % (r * r) == 0)
        return v
    V = {r: vals(r, res[r]) for r in P}

    def deficit_all(r):
        """deficit as a function of the residue a of r (array over a mod r^E)"""
        om = sum(V[s] for s in P if s != r) if len(P) > 1 else np.zeros(l, dtype=np.int64)
        mod = r ** E[r]
        idx1 = (-i) % r
        z0 = (om == 0)
        cnt_z0_r = np.bincount(idx1, weights=z0, minlength=r)        # om_other==0 and r | a+i
        a = np.arange(mod)
        hit = cnt_z0_r[a % r]
        A1 = z0.sum() - hit
        if E[r] == 2:
            cnt_z0_r2 = np.bincount((-i) % (r * r), weights=z0, minlength=r * r)
            Ar = hit - cnt_z0_r2[a]
        else:
            Ar = hit
        tot = np.maximum(0, c[0] - A1) + np.maximum(0, c[1 + P.index(r)] - Ar)
        if mu:
            q = P[-1]
            if r != q:   # elements with Omega_{<q} >= 3 cannot be displaced hosts
                omq = om - (V[q] if q in V and q != r else 0)
                b3 = (omq >= 3).sum()
                c2 = np.bincount(idx1, weights=(omq == 2), minlength=r)[a % r]
                c1 = np.bincount((-i) % (r * r), weights=(omq == 1), minlength=r * r)[a % (r * r)] if E[r] == 2 else 0
                tot = tot + mu * (b3 + c2 + c1)
        for k, s in enumerate(P):
            if s == r:
                continue
            w = (V[s] == 1) & (om == 1)
            base = w.sum()
            cnt = np.bincount(idx1, weights=w, minlength=r)
            tot = tot + np.maximum(0, c[k + 1] - (base - cnt[a % r]))
        return tot
    cur = None
    for sw in range(sweeps):
        for r in rng.sample(P, len(P)):
            d = deficit_all(r)
            mx = d.max()
            choices = np.flatnonzero(d >= mx - 1e-9)
            res[r] = int(rng.choice(list(choices)))
            V[r] = vals(r, res[r])
            cur = int(mx)
    x, M = 0, 1
    for r in P:
        m = r ** E[r]
        a = res[r] % m
        while x % m != a:
            x += M
        M *= m
    x += M * rng.randrange(1, 10 ** 6)     # randomise the higher valuations
    return x, cur


def one(args):
    seed, PMAX, LMAX = args
    rng = random.Random(seed)
    PR = [r for r in primes_upto(PMAX) if r >= 7]
    p = rng.choice(PR)
    l = int(math.exp(rng.uniform(math.log(p), math.log(LMAX))))
    Phi = rough_counts(p, l)
    cache = {}
    out = []
    P = primes_upto(p - 1)
    lcm = 1
    for r in P:
        lcm *= r ** (int(math.log(l, r)) + 1)
    xs = [("x0", 0), ("xm1", lcm - 1), ("rand", rng.randrange(10 ** 12))]
    for k in range(2):
        x, dd = hostile_x(p, l, rng)
        xs.append(("host", x))
    for kind, x in xs:
        r = check(p, l, x, Phi, cache)
        out.append((p, l, kind, r))
    return out


def main():
    seed, NT, PMAX, LMAX = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    W = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    t0 = time.time()
    with Pool(W) as pool:
        allr = []
        for o in pool.imap_unordered(one, [(seed * 100000 + k, PMAX, LMAX) for k in range(NT)]):
            allr.extend(o)
    n = len(allr)
    withdef = [a for a in allr if a[3]["deficit"] > 0]
    print("windows %d, with a deficit (some source cannot get a host with its own smooth part) %d, time %.0fs"
          % (n, len(withdef), time.time() - t0))
    for v in ("EX1", "EX1s", "EX1eq"):
        f = [a for a in withdef if not a[3][v]]
        print("  %-6s fails in %d windows" % (v, len(f)))
        for a in f[:8]:
            print("      ", a)
    md = max([a[3]["deficit"] for a in allr] or [0])
    print("largest total deficit:", md, [a for a in allr if a[3]["deficit"] == md][:3])


if __name__ == "__main__":
    main()
