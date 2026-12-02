"""t7_ex0.py -- is the induction scheme of Proposition B lossy?  Test of (EX0**), the licence statement that the same
scheme (Proposition B with k = 1) needs in order to prove the matching form of Lemma H (sources with at most ONE
prime factor below p), which is TRUE (Lemma 9.24 + Hall).
Consecutive primes q < p, length l, window K.  Sources: the p-rough t in (1, l], class 1, c_1 = Phi_p(l) - 1.
(EX0**): injection phi of the sources into K and, for every t whose host h has m_q(h) != 1, a licence
w <= l, w not p-rough-and->1, Omega_{<q}(w) <= 1, m_q(h) | w, licences distinct.  Hosts with Omega(m_q(h)) >= 2
can never be licensed.  Exact decision: own hosts (m_q(h) = 1) first, then max-flow
  class 1 -> prime r (cap #hosts with m_q(h) = r) -> licence w (r | w) -> sink.
Windows: local search over residues maximising the number of elements with Omega_{<q} >= 2 plus the deficit.
Usage: python t7_ex0.py seed ntrials PMIN PMAX [workers]"""
import sys, random, math, time
import numpy as np
import networkx as nx
from multiprocessing import Pool
from m2lib import primes_upto
from t4_ex1 import prev_prime, rough_counts
from t5_ex2 import smooth_part, mq, Omega


def hostile(p, l, rng, sweeps=5, mu=1.0):
    P = primes_upto(p - 1)
    q = P[-1]
    Q = [r for r in P if r < q]
    E = {r: 1 if r * r > l else 2 for r in Q}
    i = np.arange(1, l + 1, dtype=np.int64)
    res = {r: rng.randrange(r ** E[r]) for r in Q}

    def vals(r, a):
        v = ((a + i) % r == 0).astype(np.int64)
        if E[r] == 2:
            v += ((a + i) % (r * r) == 0)
        return v
    V = {r: vals(r, res[r]) for r in Q}
    for sw in range(sweeps):
        for r in rng.sample(Q, len(Q)):
            om = sum(V[s] for s in Q if s != r) if len(Q) > 1 else np.zeros(l, dtype=np.int64)
            a = np.arange(r ** E[r])
            idx = (-i) % r
            # number of elements with Omega_<q >= 2, and with Omega_<q == 0 (own hosts), as functions of a
            ge2 = (om >= 2).sum() + np.bincount(idx, weights=(om == 1), minlength=r)[a % r]
            if E[r] == 2:
                ge2 = ge2 + np.bincount((-i) % (r * r), weights=(om == 0), minlength=r * r)[a]
            zero = (om == 0).sum() - np.bincount(idx, weights=(om == 0), minlength=r)[a % r]
            score = ge2 - mu * zero
            best = np.flatnonzero(score >= score.max() - 1e-9)
            res[r] = int(rng.choice(list(best)))
            V[r] = vals(r, res[r])
    x, M = 0, 1
    for r in Q:
        m = r ** E[r]
        while x % m != res[r] % m:
            x += M
        M *= m
    # residue of q random, higher valuations random
    x += M * rng.randrange(1, 10 ** 6)
    return x


def check(p, l, x, Phi):
    P = primes_upto(p - 1)
    q = prev_prime(p)
    c1 = int(Phi[l]) - 1
    es = [mq(smooth_part(x + k, P), q, P) for k in range(1, l + 1)]
    own = sum(1 for e in es if e == 1)
    d = max(0, c1 - own)
    cnt = {}
    for e in es:
        if e != 1 and Omega(e) == 1:
            cnt[e] = cnt.get(e, 0) + 1
    if d == 0:
        return dict(ok=True, deficit=0, ge2=sum(1 for e in es if Omega(e) >= 2), sources=c1, own=own,
                    singly=sum(cnt.values()))
    W = [w for w in range(1, l + 1) if not (w > 1 and smooth_part(w, P) == 1) and Omega(mq(w, q, P)) <= 1]
    G = nx.DiGraph()
    G.add_edge("S", "c", capacity=d)
    for r, k in cnt.items():
        G.add_edge("c", ("r", r), capacity=k)
        for w in W:
            if w % r == 0:
                G.add_edge(("r", r), ("w", w), capacity=1)
                G.add_edge(("w", w), "T", capacity=1)
    val = nx.maximum_flow_value(G, "S", "T") if G.has_node("T") else 0
    return dict(ok=(val == d), deficit=d, flow=val, sources=c1, own=own, singly=sum(cnt.values()),
                ge2=sum(1 for e in es if Omega(e) >= 2))


def one(args):
    seed, PMIN, PMAX = args
    rng = random.Random(seed)
    PR = [r for r in primes_upto(PMAX) if r >= PMIN]
    p = rng.choice(PR)
    l = int(p * rng.uniform(1.05, 3.0))
    Phi = rough_counts(p, l)
    out = []
    for mu in (0.0, 1.0, 3.0):
        x = hostile(p, l, rng, mu=mu)
        out.append((p, l, mu, x, check(p, l, x, Phi)))
    return out


def main():
    seed, NT, PMIN, PMAX = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    W = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    t0 = time.time()
    allr = []
    with Pool(W) as pool:
        for o in pool.imap_unordered(one, [(seed * 100000 + k, PMIN, PMAX) for k in range(NT)]):
            allr.extend(o)
    bad = [a for a in allr if not a[4]["ok"]]
    print("windows %d, (EX0**) fails in %d, time %.0fs" % (len(allr), len(bad), time.time() - t0))
    bad.sort(key=lambda a: a[0])
    for a in bad[:12]:
        print("   p=%d l=%d mu=%.1f x=%d %s" % a)
    print("smallest p with a failure:", bad[0][0] if bad else None)
    allr.sort(key=lambda a: (a[4]["own"] + a[4]["singly"]) / max(1, a[4]["sources"]))
    print("tightest windows by (hosts with Omega_<q <= 1) / sources:")
    for a in allr[:8]:
        print("   p=%d l=%d mu=%.1f %s" % (a[0], a[1], a[2], {k: v for k, v in a[4].items()}))
    allr.sort(key=lambda a: -a[4]["ge2"] / a[1])
    print("largest share of elements with Omega_<q >= 2:", [(a[0], a[1], round(a[4]["ge2"] / a[1], 3)) for a in allr[:6]])


if __name__ == "__main__":
    main()
