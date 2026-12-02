"""m2lib.py -- library for attackA_four: Statement (M2) and (H4).

Setting.  p a prime, P = primes < p.  An instance is (p, H, E): H a set of primes < p, E a set of edges {r, r'}
of primes < p (r = r' allowed: a loop, standing for r^2).  U = U(H, E) is the set of positive integers divisible
by a prime of H or by r*r' for an edge {r, r'} (by r^2 for a loop).  Edges with an end in H are redundant and are
removed.  The relevant primes V are H together with the endpoints of edges.

  hosts(J)   = #{c in J : c in U}
  sources(L) = #{u <= L : u in U, u has a prime factor >= p, Omega_{<p}(u) <= 2}
  (M2):  hosts(J) >= sources(L) for every window J of L consecutive positive integers.

Variant (H4'): sources restricted further to Omega(u) <= 3 and Omega_{<p}(u) >= 1 (the sources Proposition F
really uses; see NOTES.md).

Window model.  Membership of c in U depends only on v_q(c) truncated at e_q, where e_q = 2 if q carries a loop
and q is not in H, and e_q = 1 otherwise.  A window {x+1, ..., x+L} is therefore described by the residues
a_q = x mod q^{e_q} (q in V); by the Chinese remainder theorem every tuple of residues occurs.  Minimising
over all tuples is minimising over all windows.
"""
import numpy as np
from functools import lru_cache
import random


def primes_upto(n):
    if n < 2:
        return []
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(2, n + 1) if s[i]]


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def factor(n):
    out = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


class Config:
    def __init__(self, p, H, edges):
        self.p = p
        self.P = primes_upto(p - 1)
        self.H = frozenset(H)
        adj = {r: set() for r in self.P}
        for e in edges:
            a, b = (tuple(e) * 2)[:2] if len(tuple(e)) == 1 else tuple(e)
            if a in self.H or b in self.H:
                continue
            adj[a].add(b)
            adj[b].add(a)
        self.adj = {r: frozenset(s) for r, s in adj.items()}
        self.loops = frozenset(r for r in self.P if r in self.adj[r])
        self.V = sorted(set(self.H) | {r for r in self.P if self.adj[r]})
        self.e = {q: (2 if q in self.loops else 1) for q in self.V}
        self.edges = sorted({(min(a, b), max(a, b)) for a in self.P for b in self.adj[a]})

    def key(self):
        return (self.p, tuple(sorted(self.H)), tuple(self.edges))

    def __repr__(self):
        return "Config(p=%d, H=%s, E=%s)" % (self.p, sorted(self.H), self.edges)

    # ---------- membership of a single integer ----------
    def member(self, n):
        vs = {}
        for q in self.V:
            v = 0
            m = n
            while m % q == 0 and v < 2:
                m //= q
                v += 1
            vs[q] = v
        for h in self.H:
            if vs[h] >= 1:
                return True
        for (a, b) in self.edges:
            if a == b:
                if vs[a] >= 2:
                    return True
            elif vs[a] >= 1 and vs[b] >= 1:
                return True
        return False

    # ---------- arrays over 1..N ----------
    def arrays(self, N):
        """returns dict of numpy arrays indexed 0..N (index 0 unused):
           mem (bool), smooth part sm, Omega_<p om, Omega total omt"""
        n = N + 1
        sm = np.ones(n, dtype=np.int64)
        om = np.zeros(n, dtype=np.int64)
        for q in self.P:
            pe = q
            while pe <= N:
                sm[pe::pe] *= q
                om[pe::pe] += 1
                pe *= q
        idx = np.arange(n, dtype=np.int64)
        rough = idx // np.maximum(sm, 1)  # p-rough part
        omr = np.zeros(n, dtype=np.int64)  # Omega of rough part (computed by trial on primes >= p)
        # Omega of the rough part: count prime factors >= p
        big = primes_upto(N)
        for q in big:
            if q < self.p:
                continue
            pe = q
            while pe <= N:
                omr[pe::pe] += 1
                pe *= q
        mem = self.window_vec(0, N)
        mem = np.concatenate([[False], mem])
        return dict(mem=mem, sm=sm, om=om, omt=om + omr, rough=rough)

    def window_vec(self, x, L):
        """membership of x+1..x+L"""
        i = np.arange(1, L + 1, dtype=np.int64) + x
        D1 = {q: (i % q == 0) for q in self.V}
        host = np.zeros(L, dtype=bool)
        for h in self.H:
            host |= D1[h]
        for q in self.loops:
            host |= (i % (q * q) == 0)
        for (a, b) in self.edges:
            if a != b:
                host |= D1[a] & D1[b]
        return host

    def counts_initial(self, N, variant="M2"):
        """cumulative arrays over L = 0..N: hosts in [1,L], sources, allowance"""
        A = self.arrays(N)
        mem = A['mem']
        nonsmooth = A['sm'] < np.arange(N + 1)
        nonsmooth[0] = False
        if variant == "M2":
            src = mem & nonsmooth & (A['om'] <= 2)
        elif variant == "H4p":
            src = mem & nonsmooth & (A['om'] <= 2) & (A['om'] >= 1) & (A['omt'] <= 3)
        else:
            raise ValueError(variant)
        src[0] = False
        memc = np.cumsum(mem.astype(np.int64))
        srcc = np.cumsum(src.astype(np.int64))
        return memc, srcc

    # ---------- windows given by residues ----------
    def patterns(self, q, L):
        """canonical residues of x mod q^{e_q} and their divisibility patterns on i = 1..L.
           returns list of (a, D1 bool array, D2 bool array or None)"""
        e = self.e[q]
        mod = q ** e
        i = np.arange(1, L + 1, dtype=np.int64)
        seen = {}
        out = []
        for a in range(mod):
            f1 = (-a) % q
            if f1 == 0:
                f1 = q
            f1 = min(f1, L + 1)
            if e == 2:
                f2 = (-a) % (q * q)
                if f2 == 0:
                    f2 = q * q
                f2 = min(f2, L + 1)
                sig = (f1, f2)
            else:
                sig = (f1,)
            if sig in seen:
                continue
            seen[sig] = a
            D1 = ((a + i) % q == 0)
            D2 = ((a + i) % (q * q) == 0) if e == 2 else None
            out.append((a, D1, D2))
        return out

    def host_from_residues(self, res, L):
        i = np.arange(1, L + 1, dtype=np.int64)
        D1 = {q: ((res[q] + i) % q == 0) for q in self.V}
        host = np.zeros(L, dtype=bool)
        for h in self.H:
            host |= D1[h]
        for q in self.loops:
            host |= ((res[q] + i) % (q * q) == 0)
        for (a, b) in self.edges:
            if a != b:
                host |= D1[a] & D1[b]
        return host


def residues_of_x(cfg, x):
    return {q: x % (q ** cfg.e[q]) for q in cfg.V}


# ------------------------------------------------------------------
# exact minimum of hosts over all windows of length L (DFS over residues with pruning)
# ------------------------------------------------------------------
def exact_min(cfg, L, ub=None, stop_below=None, order=None, node_limit=None):
    """Minimum over all windows of length L of hosts(J).
    ub: a known upper bound (min is < ub is searched; returns ub if nothing below ub exists... see below)
    stop_below: if given, stop as soon as a window with hosts < stop_below is found (decision mode).
    Returns (value, residues or None, nodes, complete_flag)."""
    V = order if order is not None else sorted(cfg.V, key=lambda q: (0 if q in cfg.H else 1, q))
    if not V:
        return 0, {}, 0, True
    pats = {q: cfg.patterns(q, L) for q in V}
    idx = np.arange(1, L + 1, dtype=np.int64)
    best = [L + 1 if ub is None else ub]
    best_res = [None]
    nodes = [0]
    complete = [True]
    assigned_D1 = {}
    pos = {q: k for k, q in enumerate(V)}

    def rec(k, host, cnt, res):
        nodes[0] += 1
        if node_limit is not None and nodes[0] > node_limit:
            complete[0] = False
            return True
        if k == len(V):
            if cnt < best[0]:
                best[0] = cnt
                best_res[0] = dict(res)
                if stop_below is not None and cnt < stop_below:
                    return True
            return False
        q = V[k]
        notH = ~host
        if q in cfg.H:
            W1 = np.ones(L, dtype=bool)
        else:
            W1 = np.zeros(L, dtype=bool)
            for r in cfg.adj[q]:
                if r != q and r in assigned_D1:
                    W1 |= assigned_D1[r]
        loop = q in cfg.loops
        w1 = notH & W1
        c1 = np.bincount((-idx) % q, weights=w1, minlength=q)
        if loop:
            w2 = notH & ~W1
            c2 = np.bincount((-idx) % (q * q), weights=w2, minlength=q * q)
        cand = []
        for (a, D1, D2) in pats[q]:
            t = cnt + int(c1[a % q]) + (int(c2[a % (q * q)]) if loop else 0)
            cand.append((t, a, D1, D2))
        cand.sort(key=lambda z: z[0])
        for (t, a, D1, D2) in cand:
            target = best[0] if stop_below is None else min(best[0], stop_below)
            if t >= target:
                break
            newhost = host | (D1 & W1)
            if loop:
                newhost |= D2
            assigned_D1[q] = D1
            res[q] = a
            if rec(k + 1, newhost, t, res):
                del assigned_D1[q]
                return True
            del assigned_D1[q]
            del res[q]
        return False

    rec(0, np.zeros(L, dtype=bool), 0, {})
    return best[0], best_res[0], nodes[0], complete[0]


# ------------------------------------------------------------------
# local search (coordinate descent over residues)
# ------------------------------------------------------------------
def local_min(cfg, L, rng, restarts=4, sweeps=6, starts=None):
    V = list(cfg.V)
    if not V:
        return 0, {}
    pats = {q: cfg.patterns(q, L) for q in V}
    idx = np.arange(1, L + 1, dtype=np.int64)
    best_val = None
    best_res = None
    init = list(starts or [])
    while len(init) < restarts:
        init.append({q: rng.randrange(cfg.e[q] and q ** cfg.e[q]) for q in V})
    for res0 in init:
        res = dict(res0)
        D1 = {q: ((res[q] + idx) % q == 0) for q in V}
        D2 = {q: ((res[q] + idx) % (q * q) == 0) for q in cfg.loops}

        def full():
            h = np.zeros(L, dtype=bool)
            for hh in cfg.H:
                h |= D1[hh]
            for q in cfg.loops:
                h |= D2[q]
            for (a, b) in cfg.edges:
                if a != b:
                    h |= D1[a] & D1[b]
            return h
        cur = int(full().sum())
        for sw in range(sweeps):
            improved = False
            order = V[:]
            rng.shuffle(order)
            for q in order:
                # base: hosts from generators not involving q
                base = np.zeros(L, dtype=bool)
                for hh in cfg.H:
                    if hh != q:
                        base |= D1[hh]
                for r in cfg.loops:
                    if r != q:
                        base |= D2[r]
                for (a, b) in cfg.edges:
                    if a != b and a != q and b != q:
                        base |= D1[a] & D1[b]
                nb = int(base.sum())
                notB = ~base
                if q in cfg.H:
                    W1 = np.ones(L, dtype=bool)
                else:
                    W1 = np.zeros(L, dtype=bool)
                    for r in cfg.adj[q]:
                        if r != q:
                            W1 |= D1[r]
                loop = q in cfg.loops
                c1 = np.bincount((-idx) % q, weights=notB & W1, minlength=q)
                if loop:
                    c2 = np.bincount((-idx) % (q * q), weights=notB & ~W1, minlength=q * q)
                vals = []
                for (a, d1, d2) in pats[q]:
                    t = nb + int(c1[a % q]) + (int(c2[a % (q * q)]) if loop else 0)
                    vals.append((t, rng.random(), a))
                vals.sort()
                t, _, a = vals[0]
                if t < cur or (t == cur and a != res[q]):
                    if t < cur:
                        improved = True
                    cur = t
                    res[q] = a
                    D1[q] = ((a + idx) % q == 0)
                    if loop:
                        D2[q] = ((a + idx) % (q * q) == 0)
            if not improved:
                break
        cur = int(cfg.host_from_residues(res, L).sum())
        if best_val is None or cur < best_val:
            best_val = cur
            best_res = dict(res)
    return best_val, best_res


# ------------------------------------------------------------------
# Theorem D quantities
# ------------------------------------------------------------------
@lru_cache(maxsize=None)
def _z0(l, Q):
    if l <= 0:
        return 0
    if not Q:
        return l
    q = Q[-1]
    rest = Q[:-1]
    lq = l // q
    return _z0(l, rest) - _z0(lq, tuple(r for r in rest if r <= lq))


def z0(l, Q):
    if l <= 0:
        return 0
    return _z0(l, tuple(sorted(r for r in set(Q) if r <= l)))


@lru_cache(maxsize=None)
def _Lam(M, P):
    tot = 0
    for i in range(len(P)):
        q = P[i]
        Pq = P[:i]
        for pp in P[i + 1:]:
            L = M // (q * pp)
            if L < 1:
                break
            tot += min(z0(L, Pq), i + Lam(L, Pq))
    return tot


def Lam(M, P):
    if M <= 0:
        return 0
    return _Lam(M, tuple(sorted(r for r in set(P) if 2 * r <= M)))


def thD_lower(l, Q):
    """[C3]: every window of l consecutive integers has at least this many Q-free elements"""
    if l <= 0:
        return 0
    return max(0, z0(l, Q) - len(set(Q)) - Lam(l, Q))


# ------------------------------------------------------------------
# threshold configurations from weights
# ------------------------------------------------------------------
def threshold_config(p, z, theta):
    """z: dict prime -> weight in [0,1] (primes < p); theta in [0,1).  Returns Config with
    H = {z > theta}, edges = light pairs with z_r + z_r' > theta (loops 2 z_r > theta)."""
    P = primes_upto(p - 1)
    H = [r for r in P if z.get(r, 0) > theta]
    light = [r for r in P if 0 < z.get(r, 0) <= theta]
    E = []
    for i, a in enumerate(light):
        for b in light[i:]:
            if z[a] + z[b] > theta:
                E.append((a, b))
    return Config(p, H, E)


def random_config(p, rng, pH=None, pE=None, pLoop=None):
    P = primes_upto(p - 1)
    pH = rng.random() * 0.5 if pH is None else pH
    pE = rng.random() if pE is None else pE
    pLoop = rng.random() if pLoop is None else pLoop
    H = [r for r in P if rng.random() < pH]
    rest = [r for r in P if r not in H]
    E = []
    for i, a in enumerate(rest):
        if rng.random() < pLoop:
            E.append((a, a))
        for b in rest[i + 1:]:
            if rng.random() < pE:
                E.append((a, b))
    return Config(p, H, E)


# ------------------------------------------------------------------
# order-based core decomposition (Proposition F2' of four/NOTES.md, for arbitrary (H, E))
# ------------------------------------------------------------------
def cores(cfg, order, L):
    """All cores g (as tuples of primes in the order, with multiplicity) with g <= L.
    A core is a minimal prefix y1 <= y2 <= ... <= yi (in `order`, repetition allowed) whose product is in U.
    Returns list of (g_tuple, g_value, Q) with Q = relevant primes strictly before y_i in the order."""
    pos = {q: k for k, q in enumerate(order)}
    out = []
    # state: (prefix tuple, product, set of primes in prefix with multiplicity info)

    def inU_ext(prefix_primes, prefix_counts, y):
        # is prefix*y in U, given prefix not in U?
        if y in cfg.H:
            return True
        if y in cfg.loops and prefix_counts.get(y, 0) >= 1:
            return True
        for r in cfg.adj[y]:
            if r != y and prefix_counts.get(r, 0) >= 1:
                return True
        return False

    stack = [((), 1, {})]
    while stack:
        pre, prod, cnts = stack.pop()
        k0 = pos[pre[-1]] if pre else 0
        for k in range(k0, len(order)):
            y = order[k]
            g = prod * y
            if g > L:
                continue
            if inU_ext(pre, cnts, y):
                out.append((pre + (y,), g, tuple(order[:k])))
            else:
                c2 = dict(cnts)
                c2[y] = c2.get(y, 0) + 1
                stack.append((pre + (y,), g, c2))
    return out


def cert_order(cfg, order, L, return_pieces=False):
    """CERT(order) = sum over cores of the Theorem D lower bound for the piece."""
    tot = 0
    pcs = []
    for (gt, g, Q) in cores(cfg, order, L):
        l = L // g
        b = thD_lower(l, Q)
        tot += b
        if return_pieces:
            pcs.append((gt, g, Q, l, b, z0(l, Q)))
    return (tot, pcs) if return_pieces else tot


def orders_for(cfg, z=None):
    V = list(cfg.V)
    d = {"S": sorted(V), "SD": sorted(V, reverse=True),
         "HS": sorted([q for q in V if q in cfg.H]) + sorted([q for q in V if q not in cfg.H])}
    if z is not None:
        d["W"] = sorted(V, key=lambda r: (-z.get(r, 0), r))
        d["Wd"] = sorted(V, key=lambda r: (-z.get(r, 0), -r))
    return d
