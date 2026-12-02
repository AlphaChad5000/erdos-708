"""Independent check of a greedy failure on actual integers.

Replays the greedy host by host (actual integers b in J, classes recomputed from
the sources u <= L directly), with the rule's keys recomputed from b, and checks
(M) itself by a maximum bipartite matching between sources u and hosts b
(networkx Hopcroft-Karp), so that a greedy failure is never a failure of (M).

  python verify.py P L X RULE
Rules supported: maxdem, manyfut, large, small, fewfut (keys as in gm.greedy).
"""
import math, sys
import networkx as nx


def primes_upto(n):
    return [q for q in range(2, n + 1) if all(q % d for d in range(2, int(q ** 0.5) + 1))]


def run(p, L, x, rule, check_matching=True):
    small = [q for q in primes_upto(p - 1)]
    def mp(n):
        m = 1
        for q in small:
            while n % q == 0:
                n //= q
                m *= q
        return m, n
    # classes from the sources themselves
    dem = {}
    for u in range(2, L + 1):
        m, r = mp(u)
        if r > 1:
            dem[m] = dem.get(m, 0) + 1
    classes = sorted(dem, reverse=True)
    Lp = L // p
    prim = [r for r in small if r <= Lp]
    cap = {r: max(k for k in range(0, 64) if r ** k <= Lp) for r in prim}
    def ctype(b):
        e = []
        for r in prim:
            k = 0
            while k < cap[r] and b % (r ** (k + 1)) == 0:
                k += 1
            e.append(k)
        return tuple(e)
    hosts = list(range(x + 1, x + L + 1))
    T = {b: ctype(b) for b in hosts}
    logv = {b: sum(k * math.log(r) for k, r in zip(T[b], prim)) for b in hosts}
    radix = []
    acc = 1
    for r in prim:
        radix.append(acc)
        acc *= cap[r] + 1
    rkey = {b: sum(k * w for k, w in zip(T[b], radix)) for b in hosts}
    free = set(hosts)
    fail = None
    for i, m in enumerate(classes):
        need = dem[m]
        cand = [b for b in free if b % m == 0]
        if len(cand) < need:
            fail = (m, len(cand), need)
            break
        fut = classes[i + 1:]
        def nf(b):
            return sum(1 for mm in fut if b % mm == 0)
        def fd(b):
            return sum(dem[mm] for mm in fut if b % mm == 0)
        if rule == "maxdem":
            key = lambda b: (-fd(b), logv[b], rkey[b])
        elif rule == "manyfut":
            key = lambda b: (-nf(b), logv[b], rkey[b])
        elif rule == "large":
            key = lambda b: (-logv[b], rkey[b])
        elif rule == "small":
            key = lambda b: (logv[b], rkey[b])
        elif rule == "fewfut":
            key = lambda b: (nf(b), logv[b], rkey[b])
        else:
            raise ValueError(rule)
        cand.sort(key=key)
        for b in cand[:need]:
            free.discard(b)
    out = {"classes": len(classes), "demand": sum(dem.values()), "greedy_fail": fail}
    if check_matching:
        G = nx.Graph()
        srcs = []
        for u in range(2, L + 1):
            m, r = mp(u)
            if r > 1:
                srcs.append(("u", u))
                first = (x // m + 1) * m
                for b in range(first, x + L + 1, m):
                    G.add_edge(("u", u), ("b", b))
        G.add_nodes_from(srcs)
        M = nx.bipartite.hopcroft_karp_matching(G, top_nodes=srcs)
        out["matched"] = sum(1 for s in srcs if s in M)
    return out


if __name__ == "__main__":
    p, L, x = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    print(run(p, L, x, sys.argv[4]))
