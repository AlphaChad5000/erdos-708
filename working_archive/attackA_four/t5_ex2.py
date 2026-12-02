"""t5_ex2.py -- test of statement (EX1**), the weakest licence statement that drives the induction of
Proposition B in NOTES.md.  Consecutive primes q < p, length l, window K of l consecutive integers.
Sources: S = S^p_1(l) = {u <= l : u has a prime factor >= p, Omega_{<p}(u) <= 1}; class of u = m_p(u) in {1} u P.
(EX1**): there are an injection phi: S -> K with m_p(u) | phi(u), and an injection psi from
  N = {u in S : m_q(phi(u)) != m_q(u)}  (m_q = part made of primes < q)
into W = {w <= l : Omega_{<q}(w) <= 2, w not in S} with m_q(phi(u)) | w.
Test (sufficient, not necessary): a min-cost max-flow for phi (displacement costs 1; a displaced host needs
Omega(m_q(host)) <= 2), then a bipartite matching of the displaced hosts' q-smooth parts into W.
If the first flow does not saturate, (EX1**) fails for this window for sure (no host assignment exists at all).
If the second fails, the test is inconclusive and is reported.
Windows: x = 0, x = -1 mod everything, random, and hostile windows (local search maximising the class deficit).
Usage: python t5_ex2.py seed ntrials PMAX LMAX [workers]"""
import sys, random, time, math
import numpy as np
import networkx as nx
from multiprocessing import Pool
from m2lib import primes_upto
from t4_ex1 import prev_prime, rough_counts, hostile_x


def smooth_part(b, P):
    n = 1
    for r in P:
        while b % r == 0:
            b //= r
            n *= r
    return n


def mq(n, q, P):
    e = 1
    for r in P:
        if r >= q:
            break
        while n % r == 0:
            n //= r
            e *= r
    return e


def Omega(n):
    k = 0
    d = 2
    while d * d <= n:
        while n % d == 0:
            n //= d
            k += 1
        d += 1
    return k + (1 if n > 1 else 0)


DIAG = False
ATTEMPTS = 60


def check(p, l, x, Phi):
    P = primes_upto(p - 1)
    q = prev_prime(p)
    ns = [smooth_part(x + i, P) for i in range(1, l + 1)]
    A = {}
    for n in ns:
        A[n] = A.get(n, 0) + 1
    cls = [1] + P
    c = {m: (int(Phi[l // m]) - 1 if l // m >= 1 else 0) for m in cls}
    tot = sum(c.values())
    # licence set W (p-smooth or Omega_<p >= 2, and Omega_<q <= 2); availability of licences for each q-part e
    Sset = set()
    for u in range(2, l + 1):
        mu = smooth_part(u, P)
        if mu < u and Omega(mu) <= 1:
            Sset.add(u)
    W = [w for w in range(1, l + 1) if w not in Sset and Omega(mq(w, q, P)) <= 2]
    avail = {}
    def av(e):
        if e not in avail:
            avail[e] = sum(1 for w in W if w % e == 0)
        return avail[e]
    pen = {}
    prng = random.Random(x % 1000003)
    for attempt in range(ATTEMPTS):
        G = nx.DiGraph()
        for m in cls:
            if c[m] <= 0:
                continue
            G.add_edge("S", ("c", m), capacity=c[m], weight=0)
            em = mq(m, q, P)
            for n in A:
                if n % m:
                    continue
                en = mq(n, q, P)
                if en == em:
                    G.add_edge(("c", m), ("n", n), capacity=c[m], weight=0)
                elif Omega(en) <= 2 and en <= l and av(en) > 0:
                    G.add_edge(("c", m), ("n", n), capacity=c[m], weight=1 + 2000 // av(en) + pen.get(en, 0))
        for n in A:
            if G.has_node(("n", n)):
                G.add_edge(("n", n), "T", capacity=A[n], weight=0)
        if tot == 0:
            return dict(ok=True, displaced=0, sources=0)
        flow = nx.max_flow_min_cost(G, "S", "T")
        val = sum(flow["S"][v] for v in flow["S"])
        if val < tot:
            return dict(ok=False, why="hosts", sources=tot, flow=val)
        need = {}
        for m in cls:
            if ("c", m) not in flow:
                continue
            em = mq(m, q, P)
            for v, f in flow[("c", m)].items():
                if f > 0:
                    en = mq(v[1], q, P)
                    if en != em:
                        need[en] = need.get(en, 0) + f
        nd = sum(need.values())
        if nd == 0:
            return dict(ok=True, displaced=0, sources=tot, attempts=attempt + 1)
        H = nx.DiGraph()
        for e, k in need.items():
            H.add_edge("S", ("e", e), capacity=k)
            for w in W:
                if w % e == 0:
                    H.add_edge(("e", e), ("w", w), capacity=1)
                    H.add_edge(("w", w), "T", capacity=1)
        v2, fl = nx.maximum_flow(H, "S", "T")
        if v2 == nd:
            return dict(ok=True, displaced=nd, sources=tot, W=len(W), attempts=attempt + 1)
        short = [e for e, k in need.items() if fl["S"][("e", e)] < k]
        for e in short:
            pen[e] = pen.get(e, 0) + prng.choice([500, 2000, 5000])
        # also penalise the e's that compete for the same licences (common multiples)
        for e in need:
            if e not in short and any(math.lcm(e, f) <= l for f in short) and prng.random() < 0.5:
                pen[e] = pen.get(e, 0) + prng.choice([0, 300, 1000])
    out = dict(ok=False, why="licences(heuristic)", displaced=nd, sources=tot, W=len(W))
    if DIAG:
        out["need"] = sorted(need.items())
        out["avail"] = {e: av(e) for e in need}
    return out


def one(args):
    seed, PMAX, LMAX = args
    rng = random.Random(seed)
    PR = [r for r in primes_upto(PMAX) if r >= 7]
    p = rng.choice(PR)
    l = int(math.exp(rng.uniform(math.log(p), math.log(LMAX))))
    Phi = rough_counts(p, l)
    P = primes_upto(p - 1)
    lcm = 1
    for r in P:
        lcm *= r ** (int(math.log(l, r)) + 1)
    xs = [("x0", 0), ("xm1", lcm - 1), ("rand", rng.randrange(10 ** 12))]
    for k in range(2):
        x, dd = hostile_x(p, l, rng)
        xs.append(("host", x))
    return [(p, l, kind, check(p, l, x, Phi)) for kind, x in xs]


def main():
    seed, NT, PMAX, LMAX = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    W = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    t0 = time.time()
    allr = []
    with Pool(W) as pool:
        for o in pool.imap_unordered(one, [(seed * 100000 + k, PMAX, LMAX) for k in range(NT)]):
            allr.extend(o)
    print("windows %d, time %.0fs" % (len(allr), time.time() - t0))
    bad = [a for a in allr if not a[3]["ok"]]
    print("failures: %d" % len(bad))
    for a in bad[:15]:
        print("   ", a)
    mx = max(allr, key=lambda a: a[3].get("displaced", 0))
    print("most displaced sources in one window:", mx)
    print("windows needing licences:", sum(1 for a in allr if a[3].get("displaced", 0) > 0))


if __name__ == "__main__":
    main()


def check_exact(p, l, x, Phi):
    """Exact decision of (EX1**) (with licence pool W, i.e. without using N as licences) when the class q is
    empty (c_q = 0, i.e. l < p*q).  Exchange argument (NOTES.md): every class first uses its non-displaced
    hosts; then the residual problem is the max-flow  class m -> q-part e (m | e, e != m_q(m), Omega(e) <= 2)
    -> [capacity: surplus hosts with q-part e] -> licence w in W with e | w -> sink.
    Returns None if c_q > 0 (not decided here)."""
    P = primes_upto(p - 1)
    q = prev_prime(p)
    cls = [1] + P
    c = {m: (int(Phi[l // m]) - 1 if l // m >= 1 else 0) for m in cls}
    if c[q] > 0:
        return None
    es = [mq(smooth_part(x + i, P), q, P) for i in range(1, l + 1)]
    B = {}
    for e in es:
        B[e] = B.get(e, 0) + 1
    # non-displaced use: class 1 <- e = 1 ; class r <- e = r
    d = {}
    surplus = dict(B)
    for m in cls:
        if c[m] <= 0:
            continue
        em = mq(m, q, P)
        use = min(c[m], surplus.get(em, 0))
        surplus[em] = surplus.get(em, 0) - use
        d[m] = c[m] - use
    tot = sum(d.values())
    if tot == 0:
        return dict(ok=True, displaced=0)
    Sset = set()
    for u in range(2, l + 1):
        mu = smooth_part(u, P)
        if mu < u and Omega(mu) <= 1:
            Sset.add(u)
    W = [w for w in range(1, l + 1) if w not in Sset and Omega(mq(w, q, P)) <= 2]
    G = nx.DiGraph()
    for m, dm in d.items():
        if dm <= 0:
            continue
        G.add_edge("S", ("c", m), capacity=dm)
        em = mq(m, q, P)
        for e, s in surplus.items():
            if s > 0 and e != em and e % m == 0 and Omega(e) <= 2 and e <= l:
                G.add_edge(("c", m), ("e", e), capacity=dm)
    for e, s in surplus.items():
        if G.has_node(("e", e)):
            G.add_edge(("e", e), ("f", e), capacity=s)
            for w in W:
                if w % e == 0:
                    G.add_edge(("f", e), ("w", w), capacity=1)
                    G.add_edge(("w", w), "T", capacity=1)
    val = nx.maximum_flow_value(G, "S", "T") if G.has_node("T") else 0
    return dict(ok=(val == tot), displaced=tot, flow=val)


def check_qfirst(p, l, x, Phi):
    """Sufficient test of (EX1**) when c_q > 0: class q is allocated first by priority (non-displaced hosts with
    q-part 1 and q | host, then displaced hosts whose q-part has Omega = 2, then q-part a prime r), the remaining
    classes are then decided exactly as in check_exact (their exchange argument does not involve class q),
    with class q's displaced units competing for the same licences.  ok=True certifies (EX1**) for the window."""
    P = primes_upto(p - 1)
    q = prev_prime(p)
    cls = [1] + P
    c = {m: (int(Phi[l // m]) - 1 if l // m >= 1 else 0) for m in cls}
    sp = [smooth_part(x + i, P) for i in range(1, l + 1)]
    grp = {}
    for n in sp:
        g = (mq(n, q, P), 1 if n % q == 0 else 0)
        grp[g] = grp.get(g, 0) + 1
    Sset = set()
    for u in range(2, l + 1):
        mu = smooth_part(u, P)
        if mu < u and Omega(mu) <= 1:
            Sset.add(u)
    W = [w for w in range(1, l + 1) if w not in Sset and Omega(mq(w, q, P)) <= 2]
    avail = {}

    def av(e):
        if e not in avail:
            avail[e] = sum(1 for w in W if w % e == 0)
        return avail[e]
    # stage 1: class q
    need_q = c[q]
    qfix = {}
    take = min(need_q, grp.get((1, 1), 0))
    grp[(1, 1)] = grp.get((1, 1), 0) - take
    need_q -= take
    cand = [g for g in grp if g[1] == 1 and g[0] != 1 and Omega(g[0]) <= 2 and g[0] <= l and grp[g] > 0]
    cand.sort(key=lambda g: (Omega(g[0]) == 1, -av(g[0])))
    for g in cand:
        if need_q == 0:
            break
        t = min(need_q, grp[g], av(g[0]))
        grp[g] -= t
        qfix[g[0]] = qfix.get(g[0], 0) + t
        need_q -= t
    if need_q > 0:
        return dict(ok=False, why="class q not placed")
    # stage 2: other classes, non-displaced first (exchange argument), then exact flow
    surplus = {}
    for (e, b), k in grp.items():
        surplus[e] = surplus.get(e, 0) + k
    d = {}
    for m in cls:
        if m == q or c[m] <= 0:
            continue
        em = mq(m, q, P)
        use = min(c[m], surplus.get(em, 0))
        surplus[em] = surplus.get(em, 0) - use
        d[m] = c[m] - use
    tot = sum(d.values()) + sum(qfix.values())
    if tot == 0:
        return dict(ok=True, displaced=0)
    G = nx.DiGraph()
    for e, k in qfix.items():
        G.add_edge("S", ("qf", e), capacity=k)
        for w in W:
            if w % e == 0:
                G.add_edge(("qf", e), ("w", w), capacity=1)
                G.add_edge(("w", w), "T", capacity=1)
    for m, dm in d.items():
        if dm <= 0:
            continue
        G.add_edge("S", ("c", m), capacity=dm)
        em = mq(m, q, P)
        for e, s in surplus.items():
            if s > 0 and e != em and e % m == 0 and Omega(e) <= 2 and e <= l:
                G.add_edge(("c", m), ("e", e), capacity=dm)
    for e, s in surplus.items():
        if G.has_node(("e", e)):
            G.add_edge(("e", e), ("f", e), capacity=s)
            for w in W:
                if w % e == 0:
                    G.add_edge(("f", e), ("w", w), capacity=1)
                    G.add_edge(("w", w), "T", capacity=1)
    val = nx.maximum_flow_value(G, "S", "T") if G.has_node("T") else 0
    return dict(ok=(val == tot), displaced=tot, flow=val)
