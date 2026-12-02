"""Certificates on actual integers.

(a) replay(p, L, x, rule): run gm.greedy with the rule (capped types), then replay
    its decisions on the actual integers of J = {x+1, ..., x+L}: classes and
    demands are recomputed from the sources u <= L; each class takes the recorded
    number of free integers of each capped type; the replay checks that every
    host taken is a multiple of its class, that each class first took all its
    exact hosts (capped type equal to the class) up to its demand, and reports
    the first class m whose free multiples (counted on integers: b % m == 0)
    are fewer than its sources.
(b) assignment(p, L, x): an explicit injection u -> phi(u) from the max flow,
    checked on integers (m_p(u) | phi(u), phi injective, all sources served).

  python certify.py P L X RULE
"""
import sys
import numpy as np
import gm


def smooth_part(n, small):
    m = 1
    for q in small:
        while n % q == 0:
            n //= q
            m *= q
    return m, n


def sources(p, L):
    small = [q for q in gm.primes_upto(p - 1)]
    src = {}
    for u in range(2, L + 1):
        m, r = smooth_part(u, small)
        if r > 1:
            src.setdefault(m, []).append(u)
    return src


def replay(p, L, x, rule, rng=None):
    inst = gm.Inst(p, L)
    w = inst.window(x)
    g = gm.greedy(w, rule, rng=rng, record=True)
    taken = g["taken"]
    src = sources(p, L)
    assert sorted(src, reverse=True) == inst.ms, "class list mismatch"
    assert all(len(src[m]) == int(inst.cdem[i]) for i, m in enumerate(inst.ms)), "demand mismatch"
    # actual integers by capped type index
    bytype = {}
    for i, b in enumerate(range(x + 1, x + L + 1)):
        bytype.setdefault(int(w.pos_type[i]), []).append(b)
    free = set(range(x + 1, x + L + 1))
    ckey = inst.CE.astype(np.int64) @ inst.radix
    keyidx = {int(k): j for j, k in enumerate(w.key)}
    stuck = None
    for ci, m in enumerate(inst.ms):
        need = len(src[m])
        avail = sum(1 for b in free if b % m == 0)
        if avail < need and stuck is None:
            stuck = (m, avail, need)
        ex = keyidx.get(int(ckey[ci]))
        nex = len([b for b in bytype.get(ex, []) if b in free]) if ex is not None else 0
        took_ex = int(taken[ci, ex]) if ex is not None else 0
        assert took_ex == min(nex, need) or not rule.startswith("ex") and rule not in (
            "small", "fewfut", "futdem", "maxfut", "prot", "pressure", "minfut"), ("not exact-first", m)
        for tj in np.nonzero(taken[ci])[0]:
            k = int(taken[ci, tj])
            pool = [b for b in bytype[int(tj)] if b in free]
            assert len(pool) >= k
            for b in pool[:k]:
                assert b % m == 0
                free.discard(b)
    return dict(stuck=stuck, unserved_gm=g["unserved"], first_fail_gm=g["first_fail"])


def assignment(p, L, x):
    inst = gm.Inst(p, L)
    w = inst.window(x)
    C, T = w.D.shape
    G = gm.Dinic(C + T + 2)
    s, t = C + T, C + T + 1
    edges = {}
    for ci in range(C):
        G.add(s, ci, int(inst.cdem[ci]))
        for tj in np.nonzero(w.D[ci])[0]:
            edges[(ci, int(tj))] = (ci, len(G.g[ci]))
            G.add(ci, C + int(tj), 10 ** 9)
    for tj in range(T):
        G.add(C + tj, t, int(w.S[tj]))
    F = G.maxflow(s, t)
    bytype = {}
    for i, b in enumerate(range(x + 1, x + L + 1)):
        bytype.setdefault(int(w.pos_type[i]), []).append(b)
    src = sources(p, L)
    phi = {}
    used = set()
    for (ci, tj), (a, idx) in edges.items():
        e = G.g[a][idx]
        f = 10 ** 9 - e[1]
        if f > 0:
            m = inst.ms[ci]
            for _ in range(f):
                u = src[m].pop()
                b = bytype[tj].pop()
                phi[u] = b
    small = [q for q in gm.primes_upto(p - 1)]
    ok = all(b % smooth_part(u, small)[0] == 0 for u, b in phi.items())
    inj = len(set(phi.values())) == len(phi)
    inwin = all(x < b <= x + L for b in phi.values())
    total = sum(len(v) for v in sources(p, L).values())
    return dict(flow=F, assigned=len(phi), sources=total, divisible=ok, injective=inj, in_window=inwin)


if __name__ == "__main__":
    p, L, x = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    print("greedy replay:", replay(p, L, x, sys.argv[4]))
    print("explicit (M) assignment:", assignment(p, L, x))
