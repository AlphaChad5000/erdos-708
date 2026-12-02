"""t6_chain.py -- explicit check of Proposition B (the induction step) of NOTES.md.
For consecutive primes q < p, a length L and a window J = {x+1..x+L}:
  1. phi0: an injection S^q_2(L) -> J with m_q(v) | phi0(v)  (computed by max-flow; this is (M2)_q, matching form);
  2. (phi1, psi): data of (EX1**) at (L1, J1), L1 = floor(L/q), J1 = the first L1 elements of J/q, computed by the
     exact method of t5_ex2.check_exact (only windows with c_q = 0 are used);
  3. phi is built exactly as in the proof (q-divisible sources through phi1, the others by following
     v -> theta(phi0(v)) until the host is outside O);
  4. checks: phi is injective on S^p_2(L), every value lies in J, and m_p(u) | phi(u) for every u.
Every check is on actual integers.  Usage: python t6_chain.py seed ntrials PMAX LMAX"""
import sys, random, math, time
import networkx as nx
from m2lib import primes_upto
from t4_ex1 import prev_prime, rough_counts, hostile_x
from t5_ex2 import smooth_part, mq, Omega


def m_smooth(n, bound, P):
    """part of n made of primes < bound"""
    e = 1
    for r in P:
        if r >= bound:
            break
        while n % r == 0:
            n //= r
            e *= r
    return e


def omega_below(n, bound, P):
    k = 0
    for r in P:
        if r >= bound:
            break
        while n % r == 0:
            n //= r
            k += 1
    return k


def matching_by_classes(sources, hosts, key_src, key_host):
    """injection sources -> hosts with key_src(u) | key_host(h); via max-flow on classes; returns dict or None"""
    from collections import defaultdict
    cs = defaultdict(list)
    for u in sources:
        cs[key_src(u)].append(u)
    hs = defaultdict(list)
    for h in hosts:
        hs[key_host(h)].append(h)
    G = nx.DiGraph()
    for e, us in cs.items():
        G.add_edge("S", ("c", e), capacity=len(us))
        for n in hs:
            if n % e == 0:
                G.add_edge(("c", e), ("h", n), capacity=len(us))
    for n, hh in hs.items():
        G.add_edge(("h", n), "T", capacity=len(hh))
    if not G.has_node("T"):
        return None if sources else {}
    val, fl = nx.maximum_flow(G, "S", "T")
    if val < len(sources):
        return None
    ptr = {n: 0 for n in hs}
    phi = {}
    for e, us in cs.items():
        k = 0
        for v, f in fl[("c", e)].items():
            n = v[1]
            for _ in range(f):
                phi[us[k]] = hs[n][ptr[n]]
                ptr[n] += 1
                k += 1
    return phi


def ex1_data(p, q, l, K, P, Phi):
    """explicit (phi1, psi) for (EX1**) at the window K (list of l consecutive integers), c_q = 0 case"""
    cls = [1] + P
    c = {m: (int(Phi[l // m]) - 1 if l // m >= 1 else 0) for m in cls}
    if c[q] > 0:
        return None
    rough = [t for t in range(2, l + 1) if smooth_part(t, P) == 1]
    src = {m: [m * t for t in rough if m * t <= l] for m in cls}
    for m in cls:
        assert len(src[m]) == max(0, c[m])
    byq = {}
    for h in K:
        byq.setdefault(mq(smooth_part(h, P), q, P), []).append(h)
    phi1 = {}
    used = {e: 0 for e in byq}
    need = {}
    for m in cls:
        em = mq(m, q, P)
        hs = byq.get(em, [])
        k = 0
        for u in src[m]:
            if used.get(em, 0) < len(hs):
                phi1[u] = hs[used[em]]
                used[em] += 1
            else:
                need.setdefault(m, []).append(u)
    Sset = set(u for m in cls for u in src[m])
    W = [w for w in range(1, l + 1) if w not in Sset and Omega(mq(w, q, P)) <= 2]
    surplus = {e: len(byq[e]) - used[e] for e in byq}
    G = nx.DiGraph()
    for m, us in need.items():
        G.add_edge("S", ("c", m), capacity=len(us))
        em = mq(m, q, P)
        for e, s in surplus.items():
            if s > 0 and e != em and e % m == 0 and Omega(e) <= 2 and e <= l:
                G.add_edge(("c", m), ("e", e), capacity=len(us))
    for e, s in surplus.items():
        if G.has_node(("e", e)):
            G.add_edge(("e", e), ("f", e), capacity=s)
            for w in W:
                if w % e == 0:
                    G.add_edge(("f", e), ("w", w), capacity=1)
                    G.add_edge(("w", w), "T", capacity=1)
    nd = sum(len(us) for us in need.values())
    psi = {}
    if nd:
        val, fl = nx.maximum_flow(G, "S", "T")
        if val < nd:
            return "fail"
        # licences per e
        lic = {}
        for e in surplus:
            if ("f", e) in fl:
                lic[e] = [v[1] for v, f in fl[("f", e)].items() if f > 0]
        for m, us in need.items():
            k = 0
            for v, f in fl[("c", m)].items():
                e = v[1]
                for _ in range(f):
                    u = us[k]
                    k += 1
                    phi1[u] = byq[e][used[e]]
                    used[e] += 1
                    psi[u] = lic[e].pop()
    return phi1, psi, W, Sset


INFO = dict(licence_steps=0, maxchain=0, chained=0, psi_runs=0, psi_total=0)


def run_one(p, L, x, P, Phi_cache):
    q = prev_prime(p)
    J = list(range(x + 1, x + L + 1))
    Jset = set(J)
    # sources
    S2p = [u for u in range(2, L + 1) if m_smooth(u, p, P) < u and omega_below(u, p, P) <= 2]
    S2q = [v for v in range(2, L + 1) if m_smooth(v, q, P) < v and omega_below(v, q, P) <= 2]
    phi0 = matching_by_classes(S2q, J, lambda v: m_smooth(v, q, P), lambda h: m_smooth(h, q, P))
    if phi0 is None:
        return "phi0 missing ((M2)_q fails?!)"
    L1 = L // q
    Jq = [h // q for h in J if h % q == 0]
    J1 = Jq[:L1]
    if L1 == 0:
        phi = {u: phi0[u] for u in S2p}
    else:
        if L1 not in Phi_cache:
            Phi_cache[L1] = rough_counts(p, L1)
        d = ex1_data(p, q, L1, J1, P, Phi_cache[L1])
        if d is None:
            return "skip"
        if d == "fail":
            return "ex1 fail"
        phi1, psi, W, Sset = d
        # sanity of (EX1**) data
        assert len(set(phi1.values())) == len(phi1)
        assert set(phi1) == Sset
        for u, h in phi1.items():
            assert h % m_smooth(u, p, P) == 0 and h in set(J1)
        N = [u for u in phi1 if m_smooth(phi1[u], q, P) != m_smooth(u, q, P)]
        assert set(N) == set(psi)
        assert len(set(psi.values())) == len(psi)
        for u in N:
            w = psi[u]
            assert w <= L1 and w not in Sset and omega_below(w, q, P) <= 2 and w % m_smooth(phi1[u], q, P) == 0
        O = {q * phi1[u1]: u1 for u1 in phi1}
        theta = {}
        for h, u1 in O.items():
            theta[h] = q * psi[u1] if u1 in psi else q * u1
        assert len(set(theta.values())) == len(theta)
        S2q_set = set(S2q)
        for h, v in theta.items():
            assert v in S2q_set and v % q == 0
            assert m_smooth(v, q, P) % m_smooth(h, q, P) == 0
        phi = {}
        for u in S2p:
            if u % q == 0:
                phi[u] = q * phi1[u // q]
            else:
                v = u
                steps = 0
                while phi0[v] in O:
                    v = theta[phi0[v]]
                    steps += 1
                    assert steps <= len(S2q) + 1
                    if v // q in psi or (v % q == 0 and (v // q) not in phi1):
                        INFO["licence_steps"] += 1
                INFO["maxchain"] = max(INFO["maxchain"], steps)
                INFO["chained"] += 1 if steps else 0
                phi[u] = phi0[v]
        INFO["psi_runs"] += 1 if psi else 0
        INFO["psi_total"] += len(psi)
    # checks
    vals = list(phi.values())
    assert len(set(vals)) == len(vals), "not injective"
    for u, h in phi.items():
        assert h in Jset
        assert h % m_smooth(u, p, P) == 0, (u, h)
    return "ok"


def main():
    seed, NT, PMAX, LMAX = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    rng = random.Random(seed)
    PR = [r for r in primes_upto(PMAX) if r >= 5]
    stats = {}
    t0 = time.time()
    cache = {}
    for _ in range(NT):
        p = rng.choice(PR)
        P = primes_upto(p - 1)
        L = rng.randint(p, LMAX)
        q = prev_prime(p)
        kind = rng.choice(["rand", "host", "zero"])
        if kind == "rand":
            x = rng.randrange(10 ** 9)
        elif kind == "zero":
            x = 0
        else:
            # make J/q hostile for (EX1**): hostile window K for length L//q, then x with J/q starting there
            l1 = max(1, L // q)
            k0, _ = hostile_x(p, l1, rng) if l1 >= 2 else (rng.randrange(10 ** 6), 0)
            x = q * k0          # then J/q = {k0+1, ...}
        r = run_one(p, L, x, P, {})
        stats[r] = stats.get(r, 0) + 1
    print("results:", stats, "time %.0fs" % (time.time() - t0))
    print("windows with licences used:", INFO["psi_runs"], " licences in total:", INFO["psi_total"],
          " sources routed through a chain:", INFO["chained"], " chain steps through a licence:", INFO["licence_steps"],
          " longest chain:", INFO["maxchain"])


if __name__ == "__main__":
    main()
