"""Test 3: Proposition 9.19, the construction in its proof, run literally.

For consecutive primes q < p, a length L >= q and a window J = {a+1..a+L}:
  phi0  : an injection S_q(L) -> J with m_q(u) | phi0(u)   (maximum matching, random order);
  (phi1, psi1): data of (EX) for p, L1 = floor(L/q) and each choice J1 of L1 consecutive
          elements of J/q, when such data exist;
  phi   : built exactly as in the proof (hosts O, the map theta, the sequences v_0, v_1, ...).
Checked: theta is injective with values in S_q(L) that are multiples of q; m_q(h) | m_q(theta(h));
every sequence ends, without repetition; phi is an injection S_p(L) -> J with m_p(u) | phi(u).

How (EX) is decided.  Sources (hosts) with the same p-smooth part are interchangeable.  If a
solution sends a source of part d to a host of a larger part while a host of part d is free or
is used by a source of a smaller part, an exchange gives another solution with one more
"equal" placement.  So (EX) holds iff it holds with min(n_d, h_d) equal placements for every
d, and then the rest is a flow  surplus source -> spare host -> licence.  This reduction is
compared with a brute-force search on small instances.  Every (phi1, psi1) that is used is
verified against the definition of (EX), whatever way it was found.
Usage: python test3_prop919.py [seconds]
"""
from __future__ import annotations

import random
import sys
import time
from collections import defaultdict

from common import Pplus, check_M_map, kuhn, smooth_part, smooth_upto, sources

BUDGET = float(sys.argv[1]) if len(sys.argv) > 1 else 150.0
rng = random.Random(919)


def m_injection(q: int, L: int, a: int, r=None):
    """phi0 for the prime q and the window {a+1..a+L}, or None."""
    S = sources(L, q)
    lo, hi = a + 1, a + L
    adj = {}
    for u in S:
        d = smooth_part(u, q)
        adj[u] = list(range(-(-lo // d) * d, hi + 1, d))
    phi = kuhn(adj, S, r)
    return phi if len(phi) == len(S) else None


def maxflow(cap, s, t) -> int:
    flow = 0
    while True:
        parent = {s: None}
        stack = [s]
        while stack and t not in parent:
            x = stack.pop()
            for y, c in cap[x].items():
                if c > 0 and y not in parent:
                    parent[y] = x
                    stack.append(y)
        if t not in parent:
            return flow
        y = t
        while parent[y] is not None:
            x = parent[y]
            cap[x][y] -= 1
            cap[y][x] = cap[y].get(x, 0) + 1
            y = x
        flow += 1


def ex_solve(p: int, L1: int, J1: list[int], r: random.Random, loosen: float = 0.0):
    """Data (phi1, psi1) of (EX) for (p, L1, J1), or None.

    loosen > 0 undoes some equal placements at random before the flow, to get solutions of a
    different shape (a None answer is then not a proof that (EX) fails).
    """
    S = sources(L1, p)
    W = smooth_upto(L1, p)
    by_s = defaultdict(list)
    by_h = defaultdict(list)
    for u in S:
        by_s[smooth_part(u, p)].append(u)
    for b in J1:
        by_h[smooth_part(b, p)].append(b)
    phi1 = {}
    surplus, spare = [], []
    for d in set(by_s) | set(by_h):
        us, bs = by_s.get(d, [])[:], by_h.get(d, [])[:]
        r.shuffle(us)
        r.shuffle(bs)
        k = min(len(us), len(bs))
        if loosen:
            k = sum(1 for _ in range(k) if r.random() >= loosen)
        for i in range(k):
            phi1[us[i]] = bs[i]
        surplus += us[k:]
        spare += bs[k:]
    psi1 = {}
    if surplus:
        cap = defaultdict(dict)
        edges_ub = []
        for u in surplus:
            du = smooth_part(u, p)
            cap["s"][("u", u)] = 1
            for b in spare:
                db = smooth_part(b, p)
                if db % du == 0 and db != du:
                    edges_ub.append((u, b))
        r.shuffle(edges_ub)
        for u, b in edges_ub:
            cap[("u", u)][("bi", b)] = 1
        edges_bw = []
        for b in spare:
            cap[("bi", b)][("bo", b)] = 1
            db = smooth_part(b, p)
            for w in W:
                if w % db == 0:
                    edges_bw.append((b, w))
        r.shuffle(edges_bw)
        for b, w in edges_bw:
            cap[("bo", b)][("w", w)] = 1
        for w in W:
            cap[("w", w)]["t"] = 1
        cap["t"] = cap["t"]
        if maxflow(cap, "s", "t") != len(surplus):
            return None
        for u, b in edges_ub:
            if cap[("u", u)][("bi", b)] == 0:
                phi1[u] = b
        host_w = {}
        for b, w in edges_bw:
            if cap[("bo", b)][("w", w)] == 0:
                host_w[b] = w
        for u in surplus:
            psi1[u] = host_w[phi1[u]]
    return phi1, psi1


def smooth_part_big(n: int, p: int) -> int:
    m = 1
    for r in (2, 3, 5, 7, 11, 13):
        if r >= p:
            break
        while n % r == 0:
            n //= r
            m *= r
    return m


def ex_solve_big(p: int, L1: int, J1: list[int]):
    """Decision of (EX) by the same reduction, on classes, for hosts of any size (p <= 17)."""
    W = smooth_upto(L1, p)
    ns = defaultdict(int)
    nh = defaultdict(int)
    for u in sources(L1, p):
        ns[smooth_part(u, p)] += 1
    for b in J1:
        nh[smooth_part_big(b, p)] += 1
    cap = defaultdict(dict)
    need = 0
    spare = {d: nh[d] - ns.get(d, 0) for d in nh if nh[d] > ns.get(d, 0)}
    for d, k in ns.items():
        r_ = k - nh.get(d, 0)
        if r_ > 0:
            need += r_
            cap["s"][("u", d)] = r_
            for D in spare:
                if D % d == 0:
                    cap[("u", d)][("bi", D)] = r_
    for D, c in spare.items():
        cap[("bi", D)][("bo", D)] = c
        for w in W:
            if w % D == 0:
                cap[("bo", D)][("w", w)] = 1
    for w in W:
        cap[("w", w)]["t"] = 1
    cap["t"] = cap["t"]
    return True if maxflow_cap(cap, "s", "t") == need else None


def maxflow_cap(cap, s, t) -> int:
    flow = 0
    while True:
        parent = {s: None}
        stack = [s]
        while stack and t not in parent:
            x = stack.pop()
            for y, c in cap[x].items():
                if c > 0 and y not in parent:
                    parent[y] = x
                    stack.append(y)
        if t not in parent:
            return flow
        y = t
        while parent[y] is not None:
            x = parent[y]
            cap[x][y] -= 1
            cap[y][x] = cap[y].get(x, 0) + 1
            y = x
        flow += 1


def check_EX(p: int, L1: int, J1: list[int], phi1: dict, psi1: dict) -> bool:
    """Verify (EX) from its definition."""
    if not check_M_map(p, L1, J1, phi1):
        return False
    N = {u for u in phi1 if smooth_part(phi1[u], p) != smooth_part(u, p)}
    if set(psi1.keys()) != N:
        return False
    vals = list(psi1.values())
    if len(set(vals)) != len(vals):
        return False
    W = set(smooth_upto(L1, p))
    return all(psi1[u] in W and psi1[u] % smooth_part(phi1[u], p) == 0 for u in N)


def ex_bruteforce(p: int, L1: int, J1: list[int], limit: int):
    """All data (phi1, psi1) of (EX), up to `limit` of them, by exhaustive search."""
    S = sources(L1, p)
    W = smooth_upto(L1, p)
    sols = []
    used = set()
    phi = {}

    def licences(N, i, psi, usedw):
        if len(sols) >= limit:
            return
        if i == len(N):
            sols.append((dict(phi), dict(psi)))
            return
        u = N[i]
        db = smooth_part(phi[u], p)
        for w in W:
            if w % db == 0 and w not in usedw:
                usedw.add(w)
                psi[u] = w
                licences(N, i + 1, psi, usedw)
                del psi[u]
                usedw.discard(w)

    def rec(i):
        if len(sols) >= limit:
            return
        if i == len(S):
            N = [u for u in S if smooth_part(phi[u], p) != smooth_part(u, p)]
            licences(N, 0, {}, set())
            return
        u = S[i]
        d = smooth_part(u, p)
        for b in J1:
            if b % d == 0 and b not in used:
                used.add(b)
                phi[u] = b
                rec(i + 1)
                del phi[u]
                used.discard(b)

    rec(0)
    return sols


class Broken(Exception):
    pass


def build(q: int, p: int, L: int, J: list[int], phi0: dict, phi1: dict, psi1: dict, mode: str = "proof"):
    """The map phi of the proof.  Raises Broken with a reason if a claim of the proof fails.

    mode "proof": as written.  "no_chain": phi = phi0 on sources not divisible by q (control).
    "no_licence": theta(q phi1(u1)) = q u1 for every u1 (control).
    """
    Jset = set(J)
    Sq = set(sources(L, q))
    Sp = sources(L, p)
    L1 = L // q
    Sp1 = set(sources(L1, p))
    N1 = {u1 for u1 in phi1 if smooth_part(phi1[u1], p) != smooth_part(u1, p)}
    phi = {}
    theta = {}
    O = set()
    for u in Sp:
        if u % q == 0:
            u1 = u // q
            if u1 not in Sp1:
                raise Broken("a source divisible by q is not q*u1 with u1 in S_p(L1)")
            h = q * phi1[u1]
            if h not in Jset:
                raise Broken("q*phi1(u1) not in J")
            if h in O:
                raise Broken("hosts of O not distinct")
            if h % smooth_part(u, p) != 0:
                raise Broken("m_p(q u1) does not divide q phi1(u1)")
            phi[u] = h
            O.add(h)
            if u1 in N1 and mode != "no_licence":
                theta[h] = q * psi1[u1]
            else:
                theta[h] = q * u1
    if len({q * u1 for u1 in Sp1}) != len(O) or len(O) != len(Sp1):
        raise Broken("O does not have one host for each u1")
    tv = list(theta.values())
    if len(set(tv)) != len(tv):
        raise Broken("theta not injective")
    for h, t in theta.items():
        if not (1 <= t <= L) or t % q != 0 or t not in Sq:
            raise Broken("theta value not a multiple of q in S_q(L)")
        if mode == "proof" and smooth_part(t, q) % smooth_part(h, q) != 0:
            raise Broken("m_q(h) does not divide m_q(theta(h))")
    maxlen = 0
    for u in Sp:
        if u % q != 0:
            if u not in Sq:
                raise Broken("source not in S_q(L)")
            v = u
            seen = {u}
            k = 0
            if mode != "no_chain":
                while phi0[v] in O:
                    nxt = theta[phi0[v]]
                    if mode == "proof":
                        mv, mh, mn = smooth_part(v, q), smooth_part(phi0[v], q), smooth_part(nxt, q)
                        if mh % mv != 0 or mn % mh != 0:
                            raise Broken("m_q(v_i) | m_q(phi0(v_i)) | m_q(v_{i+1}) fails")
                    v = nxt
                    k += 1
                    if v in seen:
                        raise Broken("sequence repeats")
                    seen.add(v)
                    if v not in phi0:
                        raise Broken("v_i outside the domain of phi0")
            maxlen = max(maxlen, k)
            phi[u] = phi0[v]
    if not check_M_map(p, L, J, phi):
        vals = list(phi.values())
        if len(set(vals)) != len(vals):
            raise Broken("phi not injective")
        raise Broken("phi fails m_p(u) | phi(u) or leaves J")
    return phi, maxlen, len(N1)


stats = defaultdict(int)
reasons = defaultdict(int)
examples: list[str] = []


def one_instance(q: int, p: int, L: int, a: int, tag: str, all_solutions: bool = False):
    J = list(range(a + 1, a + L + 1))
    L1 = L // q
    stats[f"{tag} instances"] += 1
    phi0 = m_injection(q, L, a, rng)
    if phi0 is None:
        stats[f"{tag} (M) for q FAILS"] += 1
        return
    assert check_M_map(q, L, J, phi0)
    direct = m_injection(p, L, a) is not None
    if not direct:
        stats[f"{tag} (M) for p FAILS (direct matching)"] += 1
    Jq = [b // q for b in J if b % q == 0]
    any_ex = False
    for t in range(len(Jq) - L1 + 1):
        J1 = Jq[t : t + L1]
        stats[f"{tag} (J, J1) pairs"] += 1
        sol = ex_solve(p, L1, J1, rng)
        if L1 <= 9 and len(sources(L1, p)) <= 6:
            bf = ex_bruteforce(p, L1, J1, 1)
            stats[f"{tag} EX decision cross-checked by brute force"] += 1
            if bool(bf) != (sol is not None):
                stats[f"{tag} EX DECISION MISMATCH"] += 1
        if sol is None:
            stats[f"{tag} (EX) fails for this J1"] += 1
            continue
        any_ex = True
        stats[f"{tag} (EX) holds for this J1"] += 1
        sols = [sol]
        s2 = ex_solve(p, L1, J1, rng, loosen=0.3)
        if s2 is not None:
            sols.append(s2)
        if all_solutions:
            sols += ex_bruteforce(p, L1, J1, 400)
        for phi1, psi1 in sols:
            if not check_EX(p, L1, J1, phi1, psi1):
                stats[f"{tag} EX DATA INVALID (bug in my solver)"] += 1
                continue
            ph0 = m_injection(q, L, a, rng)
            stats[f"{tag} constructions"] += 1
            try:
                _, maxlen, nlic = build(q, p, L, J, ph0, phi1, psi1)
                stats[f"{tag} constructions OK"] += 1
                if nlic:
                    stats[f"{tag} constructions with a licence in use"] += 1
                if maxlen >= 1:
                    stats[f"{tag} constructions with a sequence of length >= 1"] += 1
                if maxlen >= 2:
                    stats[f"{tag} constructions with a sequence of length >= 2"] += 1
                stats[f"{tag} longest sequence"] = max(stats[f"{tag} longest sequence"], maxlen)
            except Broken as e:
                stats[f"{tag} CONSTRUCTION BREAKS"] += 1
                reasons[f"{tag}: {e}"] += 1
                if len(examples) < 15:
                    examples.append(f"{tag} q={q} p={p} L={L} a={a} J1={J1[0]}..{J1[-1]}: {e}")
            # controls on the same data
            for mode in ("no_chain", "no_licence"):
                stats[f"{tag} control {mode} runs"] += 1
                try:
                    build(q, p, L, J, ph0, phi1, psi1, mode)
                except Broken:
                    stats[f"{tag} control {mode} breaks"] += 1
    if any_ex and not direct:
        stats[f"{tag} PROPOSITION CONTRADICTED ((EX) and (M)_q hold, (M)_p fails)"] += 1
    if not any_ex and direct:
        stats[f"{tag} hypothesis (EX) fails for every J1 although (M) for p holds"] += 1


def main():
    t0 = time.time()
    plan = [  # (q, p, Lmax, share, exhaustive positions?)
        (2, 3, 80, 0.22, True),
        (3, 5, 120, 0.22, False),
        (5, 7, 200, 0.20, False),
        (7, 11, 280, 0.14, False),
        (11, 13, 330, 0.08, False),
    ]
    main_budget = BUDGET * 0.86
    carry = 0.0
    for q, p, Lmax, share, exhaustive in plan:
        tag = f"({q},{p})"
        t1 = time.time()
        deadline = t1 + main_budget * share + carry
        # tiny instances first, with every solution of (EX)
        for L in range(q, min(Lmax, 9 * q) + 1):
            for a in range(0, 2 * q * 8):
                if time.time() > t1 + 0.25 * (deadline - t1):
                    break
                one_instance(q, p, L, a, tag, all_solutions=(L // q <= 8))
        if exhaustive:
            L_done = q - 1
            for L in range(q, Lmax + 1):
                if time.time() > deadline:
                    break
                for a in range(0, 4 * L):
                    one_instance(q, p, L, a, tag)
                L_done = L
            print(f"{tag}: every L <= {L_done} with every a < 4L (all residues that matter)")
        else:
            n = 0
            while time.time() < deadline:
                L = rng.randint(q, Lmax)
                a = rng.choice([rng.randint(0, 200), rng.randint(0, 10**4), rng.randint(0, 10**6)])
                one_instance(q, p, L, a, tag)
                n += 1
            print(f"{tag}: {n} random (L, a), L <= {Lmax}, a <= 10^6, plus small cases")
        carry = max(0.0, deadline - time.time())

    # control: primes that are not consecutive
    for q, p, Lmax in ((2, 5, 60), (3, 7, 90)):
        tag = f"CONTROL not consecutive ({q},{p})"
        deadline = time.time() + BUDGET * 0.05
        while time.time() < deadline:
            L = rng.randint(q, Lmax)
            a = rng.randint(0, 2000)
            one_instance(q, p, L, a, tag)

    # self-test of the (EX) decision on host sets that are NOT windows, where (EX) often fails
    deadline = time.time() + 6
    n = agree_yes = agree_no = mism = 0
    while time.time() < deadline:
        pp = rng.choice([3, 5, 7])
        L1 = rng.randint(pp, 11)
        S = sources(L1, pp)
        if len(S) > 6:
            continue
        start = rng.randint(1, 300)
        pool = list(range(start, start + L1 + 3))
        hosts = sorted(rng.sample(pool, rng.randint(len(S), min(len(pool), len(S) + 3))))
        fl = ex_solve(pp, L1, hosts, rng) is not None
        bf = bool(ex_bruteforce(pp, L1, hosts, 1))
        n += 1
        if fl != bf:
            mism += 1
        elif fl:
            agree_yes += 1
        else:
            agree_no += 1
    print(f"(EX) decision self-test on arbitrary host sets: {n} cases, both yes {agree_yes}, both no {agree_no}, mismatches {mism}")

    # side scan: does (EX) itself hold for longer windows?  (not needed for the proposition)
    deadline = time.time() + 12
    scan = defaultdict(int)
    first_fail = {}
    while time.time() < deadline:
        pp = rng.choice([3, 5, 7, 11, 13])
        L1 = rng.randint(pp, 400)
        start = rng.choice([rng.randint(1, 500), rng.randint(1, 10**5), rng.randint(1, 10**9)])
        J1 = list(range(start, start + L1))
        scan[pp] += 1
        if ex_solve_big(pp, L1, J1) is None:
            scan[f"{pp} FAIL"] += 1
            if pp not in first_fail or L1 < first_fail[pp][0]:
                first_fail[pp] = (L1, start)
    print("side scan of (EX) for random windows, L1 <= 400:", dict(scan), "smallest failing (L1, start) per p:", first_fail)

    print(f"elapsed {time.time() - t0:.1f} s")
    for k in sorted(stats):
        print(f"{k:86s} {stats[k]}")
    print("reasons for breaks:")
    for k in sorted(reasons):
        print(f"   {k:80s} {reasons[k]}")
    for e in examples:
        print("   example:", e)


if __name__ == "__main__":
    main()
