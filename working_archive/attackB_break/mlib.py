"""Core library for the adversarial attack on Statement (M) and (HS).

Window model.  A window J = {x+1, ..., x+L}.  For each prime q < p let E_q be the
least E with q^E >= L.  The window is described by offsets a_q in [0, ncand_q):
position i (0 <= i < L, the integer x+1+i) has
        v_q(x+1+i) = v_q(i - a_q)   for i != a_q,      = E_q  for i = a_q.
This is realised by any x with x+1 == q^E_q - a_q  (mod q^(E_q+1)) for every q
(construct_x).  Every window is, for the p-smooth parts, of this form except that the
element divisible by q^E_q may have a larger valuation; a larger valuation only
enlarges smooth parts, hence only adds hosts to every up-set, so the adversary loses
nothing by the restriction (monotonicity; see NOTES.md).  For a_q >= L the pattern
only depends on a_q mod q^(E_q-1); candidates are a in [0, min(q^E, L+q^(E-1))).
"""
from __future__ import annotations

import math
import random
from fractions import Fraction

import numpy as np

try:
    import networkx as nx
except ImportError:  # pragma: no cover
    nx = None


# ----------------------------------------------------------------------------
# elementary
# ----------------------------------------------------------------------------
def primes_upto(n):
    if n < 2:
        return []
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i:: i] = False
    return [int(v) for v in np.nonzero(s)[0]]


def primes_below(p):
    return [q for q in primes_upto(p - 1)]


def is_prime(n):
    if n < 2:
        return False
    for q in range(2, int(n ** 0.5) + 1):
        if n % q == 0:
            return False
    return True


def next_prime(n):
    n += 1
    while not is_prime(n):
        n += 1
    return n


def Eq(q, L):
    E = 0
    t = 1
    while t < L:
        t *= q
        E += 1
    return max(E, 1)


def ncand(q, L):
    E = Eq(q, L)
    return min(q ** E, L + q ** (E - 1))


def vq_of(t, q, E):
    """valuation pattern for an integer array t, with t = 0 -> E (exact for |t| < q^E)."""
    v = np.zeros(t.shape, dtype=np.int8)
    qk = 1
    for _ in range(E):
        qk *= q
        v += (t % qk == 0)
    return v


# ----------------------------------------------------------------------------
# the source side (depends on p and L only)
# ----------------------------------------------------------------------------
class SourceData:
    def __init__(self, p, L):
        self.p, self.L = p, L
        self.qs = primes_below(p)
        mp = np.ones(L + 1, dtype=np.int64)
        for q in self.qs:
            qk = q
            while qk <= L:
                mp[qk::qk] *= q
                qk *= q
        mp[0] = 0
        self.mp = mp
        u = np.arange(L + 1, dtype=np.int64)
        self.smooth = (mp == u)
        self.smooth[0] = False
        rough = (mp == 1)
        rough[0] = False
        self.Phi = np.cumsum(rough)          # Phi[y] = #{1<=u<=y p-rough} (1 counts)
        self.B = L // p                       # source classes are m <= B
        src = mp[1:][~self.smooth[1:]]
        self.src_sorted = np.sort(src)        # smooth parts of the sources
        self.nsrc = len(src)
        sm = np.nonzero(self.smooth)[0]
        self.smooth_sorted = np.sort(sm)      # smooth numbers <= L
        # thresholds: p-smooth X in [1, B]
        self.Xs = np.array([x for x in range(1, self.B + 1) if self.smooth[x]], dtype=np.int64)
        self.S_of_X = self.nsrc - np.searchsorted(self.src_sorted, self.Xs, side='right')
        self.A_of_X = len(sm) - np.searchsorted(self.smooth_sorted, self.Xs, side='right')
        self.EX0 = self.S_of_X + self.A_of_X  # #{u<=L : m_p(u) > X}
        # source-range allowance A'(X) = #{p-smooth m in (X, B]} (number of source classes above X)
        smB = self.smooth_sorted[self.smooth_sorted <= self.B]
        self.Ap_of_X = len(smB) - np.searchsorted(smB, self.Xs, side='right')
        self.EpX0 = self.S_of_X + self.Ap_of_X

    def s_class(self, d):
        return int(self.Phi[self.L // d]) - 1


# ----------------------------------------------------------------------------
# windows
# ----------------------------------------------------------------------------
class Window:
    """Exponent matrix of a window given by offsets."""

    def __init__(self, p, L, offsets=None, rng=None):
        self.p, self.L = p, L
        self.qs = primes_below(p)
        self.nq = len(self.qs)
        self.E = [Eq(q, L) for q in self.qs]
        self.nc = [ncand(q, L) for q in self.qs]
        self.logq = np.array([math.log(q) for q in self.qs])
        self.pos = np.arange(L, dtype=np.int64)
        # pattern arrays: pat[j][t + nc-1] = v_q(t) for t in [-(nc-1), L-1]
        self.pat = []
        for j, q in enumerate(self.qs):
            t = np.arange(-(self.nc[j] - 1), L, dtype=np.int64)
            self.pat.append(vq_of(t, q, self.E[j]))
        if offsets is None:
            offsets = initial_segment_offsets(p, L)
        self.a = list(offsets)
        self.V = np.zeros((L, self.nq), dtype=np.int8)
        for j in range(self.nq):
            self.V[:, j] = self.column(j, self.a[j])
        self.logm = self.V.astype(np.float64) @ self.logq

    def column(self, j, a):
        o = self.nc[j] - 1 - a
        return self.pat[j][o: o + self.L]

    def set_offset(self, j, a):
        col = self.column(j, a)
        self.logm += (col.astype(np.float64) - self.V[:, j]) * self.logq[j]
        self.V[:, j] = col
        self.a[j] = a

    def recompute_logm(self):
        self.logm = self.V.astype(np.float64) @ self.logq

    def smooth_parts_capped(self, cap):
        m = np.ones(self.L, dtype=np.int64)
        for j, q in enumerate(self.qs):
            qq = np.array([min(q ** e, cap + 1) for e in range(self.E[j] + 1)], dtype=np.int64)
            f = qq[self.V[:, j]]
            big = m > (cap + 1) // f          # product would exceed cap+1: saturate (no overflow)
            m = np.where(big, cap + 1, np.minimum(m * np.where(big, 1, f), cap + 1))
        return m

    def copy(self):
        w = Window.__new__(Window)
        for k, v in self.__dict__.items():
            setattr(w, k, v)
        w.a = list(self.a)
        w.V = self.V.copy()
        w.logm = self.logm.copy()
        return w


def initial_segment_offsets(p, L):
    """the window {1, ..., L}: x = 0, x+1+i = i+1 == 0 mod q^E iff i = q^E - 1.
    If q^E - 1 >= L there is no centre in the window and the pattern only depends on
    a mod q^(E-1); we take the representative in [L, L + q^(E-1))."""
    offs = []
    for q in primes_below(p):
        E = Eq(q, L)
        a = q ** E - 1
        if a >= L:
            a = L + ((a - L) % (q ** (E - 1)))
        assert a < ncand(q, L)
        offs.append(a)
    return offs


def random_offsets(p, L, rng):
    return [rng.randrange(ncand(q, L)) for q in primes_below(p)]


def centred_offsets(p, L, c=None):
    if c is None:
        c = L // 2
    return [c for _ in primes_below(p)]


# ----------------------------------------------------------------------------
# realisation by CRT and evaluation on actual integers
# ----------------------------------------------------------------------------
def crt(residues):
    """residues: list of (r, mod) with pairwise coprime moduli -> (x mod M, M)."""
    x, M = 0, 1
    for r, m in residues:
        # solve x + M*t == r mod m
        t = ((r - x) * pow(M, -1, m)) % m
        x += M * t
        M *= m
    return x % M, M


def construct_x(p, L, offsets):
    """x with: x+1 == q^E - a_q mod q^(E+1) for each q < p.  Returns x (>= 0)."""
    res = []
    for q, a in zip(primes_below(p), offsets):
        E = Eq(q, L)
        mod = q ** (E + 1)
        res.append(((q ** E - a) % mod, mod))
    r, M = crt(res)
    xp1 = r if r > 0 else M
    return xp1 - 1


def smooth_part_int(n, qs):
    m = 1
    for q in qs:
        while n % q == 0:
            n //= q
            m *= q
    return m


def actual_window_smooth_parts(p, L, x, bigcheck=0):
    """p-smooth parts of x+1..x+L computed from the integer x itself (Python ints).
    v_q(x+1+i) is read off t = (x+1+i) mod q^K with q^K > 4L; if t == 0 the valuation is
    computed from the big integer.  bigcheck: number of random positions re-done by full
    trial division of the big integer."""
    qs = primes_below(p)
    mvals = [1] * L
    for q in qs:
        K = 1
        while q ** K <= 4 * L:
            K += 1
        mod = q ** K
        r = (x + 1) % mod
        for i in range(L):
            ti = (r + i) % mod
            if ti == 0:
                n = x + 1 + i
                e = 0
                while n % q == 0:
                    n //= q
                    e += 1
            else:
                e = 0
                while ti % q == 0:
                    ti //= q
                    e += 1
            if e:
                mvals[i] *= q ** e
    if bigcheck:
        rr = random.Random(12345)
        for _ in range(bigcheck):
            i = rr.randrange(L)
            assert smooth_part_int(x + 1 + i, qs) == mvals[i]
    return mvals


# ----------------------------------------------------------------------------
# threshold up-sets {m_p > X}  (statement (HS))
# ----------------------------------------------------------------------------
def hs_profile(sd: SourceData, mw_capped):
    """For every p-smooth X in [1,B]: D = H - S, E = S + A - H, A.  mw_capped: window smooth parts
    capped (any cap > B is fine)."""
    ms = np.sort(mw_capped)
    H = sd.L - np.searchsorted(ms, sd.Xs, side='right')
    D = H - sd.S_of_X
    E = sd.EX0 - H
    return D, E, sd.A_of_X


def hs_summary(sd, mw_capped, tmin=None, tmax=None):
    """Worst threshold X for a window.  rho_full = E/A (A = #{smooth in (X,L]}, as in HANDOFF);
    rho' = E'/A' = 1 - D/A' with A' = #{smooth in (X,B]} (number of source classes above X);
    (HS) fails at X iff D < 0 iff rho' > 1 iff rho_full > 1."""
    D, E, A = hs_profile(sd, mw_capped)
    Ap = sd.Ap_of_X
    t = sd.L / sd.Xs
    mask = np.ones(len(sd.Xs), dtype=bool)
    if tmin is not None:
        mask &= t >= tmin
    if tmax is not None:
        mask &= t <= tmax
    mask &= Ap > 0
    if not mask.any():
        return None
    rp = np.where(mask, 1.0 - D / np.maximum(Ap, 1), -np.inf)
    rf = np.where(mask, E / np.maximum(A, 1), -np.inf)
    dS = np.where(mask, D / np.maximum(sd.S_of_X, 1), np.inf)
    k = int(np.argmax(rp))
    kf = int(np.argmax(rf))
    ks = int(np.argmin(dS))
    kd = int(np.argmin(np.where(mask, D, 10 ** 18)))
    return dict(rho_p=float(rp[k]), X=int(sd.Xs[k]), D_at=int(D[k]), Ap_at=int(Ap[k]), S_at=int(sd.S_of_X[k]),
                A_at=int(A[k]), rho_full=float(rf[kf]), X_full=int(sd.Xs[kf]),
                D_over_S=float(dS[ks]), X_DS=int(sd.Xs[ks]), Dmin=int(D[kd]), X_Dmin=int(sd.Xs[kd]))


# ----------------------------------------------------------------------------
# general up-sets: exact closure by minimum cut
# ----------------------------------------------------------------------------
def smooth_numbers_upto(B, qs):
    """list of (d, exponent tuple) for all qs-smooth d <= B, in DFS order from 1."""
    out = []
    nq = len(qs)

    def rec(d, j, e):
        out.append((d, tuple(e)))
        for k in range(j, nq):
            q = qs[k]
            if d * q > B:
                break
            e[k] += 1
            rec(d * q, k, e)
            e[k] -= 1

    rec(1, 0, [0] * nq)
    out.sort()
    return out


class Lattice:
    """p-smooth numbers d <= B with their exponent vectors and class sizes s_d."""

    def __init__(self, sd: SourceData, control=False):
        """control=True: NEGATIVE CONTROL, the false statement in which every u in [2, L]
        (smooth ones included) is a source; then the lattice goes up to L and s_d = Phi_d - [d == 1]."""
        self.sd = sd
        self.qs = sd.qs
        self.Bm = sd.L if control else sd.B
        self.nodes = smooth_numbers_upto(self.Bm, self.qs)
        self.d = np.array([d for d, _ in self.nodes], dtype=np.int64)
        self.idx = {d: k for k, (d, _) in enumerate(self.nodes)}
        self.ex = np.array([e for _, e in self.nodes], dtype=np.int16).reshape(len(self.nodes), len(self.qs))
        self.Phi = np.array([int(sd.Phi[sd.L // d]) for d in self.d], dtype=np.int64)
        self.s = self.Phi - 1
        if control:
            self.Phi = self.Phi + (self.d >= 2)   # so that s = Phi - 1 counts the smooth source too
            self.s = self.Phi - 1
        # children: (k, j, child index) with d*q <= Bm
        self.children = []
        for k, (d, e) in enumerate(self.nodes):
            ch = []
            for j, q in enumerate(self.qs):
                if d * q <= self.Bm:
                    ch.append((j, self.idx[d * q]))
            self.children.append(ch)
        # parent for DFS position computation: d / (largest prime factor) etc.
        self.parent = [-1] * len(self.nodes)
        self.pj = [-1] * len(self.nodes)
        for k, (d, e) in enumerate(self.nodes):
            if d == 1:
                continue
            j = max(jj for jj in range(len(self.qs)) if e[jj] > 0)
            self.parent[k] = self.idx[d // self.qs[j]]
            self.pj[k] = j


def host_structure(lat: Lattice, V):
    """For every lattice node d: maximal hosts (window positions i such that d | m(i) and
    no d*q <= B divides m(i)).  Returns list of (node index, positions array)."""
    n = len(lat.nodes)
    posl = [None] * n
    L = V.shape[0]
    posl[0] = np.arange(L, dtype=np.int64)
    order = sorted(range(n), key=lambda k: lat.d[k])
    for k in order:
        if k == 0:
            continue
        par, j = lat.parent[k], lat.pj[k]
        pp = posl[par]
        posl[k] = pp[V[pp, j] >= lat.ex[k, j]]
    maxpos = []
    for k in range(n):
        pp = posl[k]
        ok = np.ones(len(pp), dtype=bool)
        for (j, c) in lat.children[k]:
            ok &= V[pp, j] <= lat.ex[k, j]
        maxpos.append(pp[ok])
    return posl, maxpos


def build_groups(lat, maxpos, L):
    """hosts with a single maximal node are attached to that node; the others are grouped by
    their set of maximal nodes.  Returns (single_cap[n], groups dict tuple->count)."""
    n = len(lat.nodes)
    single = np.zeros(n, dtype=np.int64)
    cnt = np.zeros(L, dtype=np.int64)
    for k in range(n):
        cnt[maxpos[k]] += 1
    multi_pairs_i = []
    multi_pairs_k = []
    for k in range(n):
        pp = maxpos[k]
        one = cnt[pp] == 1
        single[k] += int(one.sum())
        if (~one).any():
            multi_pairs_i.append(pp[~one])
            multi_pairs_k.append(np.full(int((~one).sum()), k, dtype=np.int64))
    groups = {}
    if multi_pairs_i:
        I = np.concatenate(multi_pairs_i)
        K = np.concatenate(multi_pairs_k)
        o = np.lexsort((K, I))
        I, K = I[o], K[o]
        brk = np.nonzero(np.diff(I))[0] + 1
        starts = np.concatenate([[0], brk])
        ends = np.concatenate([brk, [len(I)]])
        for s0, e0 in zip(starts, ends):
            key = tuple(K[s0:e0].tolist())
            groups[key] = groups.get(key, 0) + 1
    return single, groups


def closure_min(lat, single, groups, lam=Fraction(1)):
    """max over up-sets U (of lattice nodes) of  sum_{d in U} (Phi_d - lam) - H(U).
    Returns (value as Fraction, U as sorted list of node indices).  Exact (integer caps)."""
    num, den = lam.numerator, lam.denominator
    G = nx.DiGraph()
    n = len(lat.nodes)
    INF = 10 ** 15
    total = 0
    for k in range(n):
        c = int(den * lat.Phi[k] - num)
        if c > 0:
            G.add_edge('S', k, capacity=c)
            total += c
        elif c < 0:
            # negative weight node: weight to keep = Phi-lam < 0 behaves like host cost
            G.add_edge(k, 'T', capacity=-c)
        if single[k]:
            G.add_edge(k, 'T', capacity=int(den * single[k]) + (G[k]['T']['capacity'] if G.has_edge(k, 'T') else 0))
        for (j, ch) in lat.children[k]:
            G.add_edge(k, ch, capacity=INF)
    for gi, (key, c) in enumerate(groups.items()):
        g = ('g', gi)
        G.add_edge(g, 'T', capacity=int(den * c))
        for k in key:
            G.add_edge(k, g, capacity=INF)
    if 'S' not in G:
        return Fraction(0), []
    if 'T' not in G:
        G.add_node('T')
    cut, (Sside, Tside) = nx.minimum_cut(G, 'S', 'T', flow_func=nx.algorithms.flow.boykov_kolmogorov)
    val = Fraction(total - cut, den)
    U = sorted(k for k in Sside if isinstance(k, (int, np.integer)))
    return val, U


def upset_counts(lat, single, groups, U):
    """for a set U of lattice nodes closed upward within the lattice: S(U), A'(U), Phi-sum, H(U)."""
    Us = set(U)
    Ssum = int(sum(lat.s[k] for k in U))
    Aprime = len(U)
    H = int(sum(single[k] for k in U))
    for key, c in groups.items():
        if any(k in Us for k in key):
            H += c
    return dict(S=Ssum, A=Aprime, H=H, D=H - Ssum, E=Ssum + Aprime - H)


def hall_analysis(sd, lat, V, want_ratio=True, maxit=30):
    """Exact: deficit of (M) (0 means (M) holds) and the ratio rho' = max_U E'(U)/A'(U)
    (fraction of the allowance #(U cap [1,B]) used; (M) <=> rho' <= 1)."""
    posl, maxpos = host_structure(lat, V)
    single, groups = build_groups(lat, maxpos, V.shape[0])
    defval, Udef = closure_min(lat, single, groups, Fraction(1))
    res = dict(deficit=defval, nnodes=len(lat.nodes), ngroups=len(groups))
    if not want_ratio:
        return res
    lam = Fraction(-10 ** 6)        # start far below: rho' may be negative (spare hosts)
    best = None
    for it in range(maxit):
        val, U = closure_min(lat, single, groups, lam)
        if val <= 0 or not U:
            break
        c = upset_counts(lat, single, groups, U)
        newlam = Fraction(c['E'], c['A'])
        best = (U, c)
        if newlam <= lam:
            break
        lam = newlam
    res['rho'] = lam
    if best is not None:
        U, c = best
        res['U_counts'] = c
        res['U_gens'] = [int(lat.d[k]) for k in minimal_elements(lat, U)]
        res['U'] = U
    res['single'] = single
    res['groups'] = groups
    return res


def minimal_elements(lat, U):
    Us = set(U)
    out = []
    for k in U:
        d = int(lat.d[k])
        isMin = True
        for j, q in enumerate(lat.qs):
            if d % q == 0 and lat.idx.get(d // q, -1) in Us:
                isMin = False
                break
        if isMin:
            out.append(k)
    return out


# ----------------------------------------------------------------------------
# direct verification on individual integers
# ----------------------------------------------------------------------------
def direct_hall_check(p, L, x, gens):
    """Hall's condition for the source set X = {u <= L : P+(u) >= p, some g in gens divides m_p(u)}
    computed on the actual integers: returns (|X|, |N(X)|) with N(X) = {c in J : m_p(u) | c for some u in X}."""
    qs = primes_below(p)
    srcs = []
    for u in range(1, L + 1):
        m = smooth_part_int(u, qs)
        if m == u:
            continue
        if any(m % g == 0 for g in gens):
            srcs.append(m)
    mods = sorted(set(srcs))
    # minimal moduli suffice for the neighbourhood
    mins = [m for m in mods if not any(m != m2 and m % m2 == 0 for m2 in mods)]
    nb = set()
    for m in mins:
        r = (-(x + 1)) % m
        for i in range(r, L, m):
            nb.add(i)
    return len(srcs), len(nb)


def direct_max_matching(p, L, x):
    """Maximum matching sources -> window elements on individual numbers (Kuhn's algorithm with
    implicit adjacency).  Only for small L.  Returns (number of sources, matching size)."""
    qs = primes_below(p)
    srcm = []
    for u in range(1, L + 1):
        m = smooth_part_int(u, qs)
        if m != u:
            srcm.append(m)
    srcm.sort(reverse=True)  # big smooth parts first (fewest neighbours)
    owner = [-1] * L
    import sys
    sys.setrecursionlimit(100000)

    def nbrs(m):
        r = (-(x + 1)) % m
        return range(r, L, m)

    def try_aug(s, seen):
        for c in nbrs(srcm[s]):
            if c in seen:
                continue
            seen.add(c)
            if owner[c] == -1 or try_aug(owner[c], seen):
                owner[c] = s
                return True
        return False

    matched = 0
    for s in range(len(srcm)):
        # greedy first
        done = False
        for c in nbrs(srcm[s]):
            if owner[c] == -1:
                owner[c] = s
                matched += 1
                done = True
                break
        if not done:
            if try_aug(s, set()):
                matched += 1
    return len(srcm), matched


# ----------------------------------------------------------------------------
# full-allowance ratio for general up-sets (lower bound via owners), exact min cut
# ----------------------------------------------------------------------------
def owner_counts(lat):
    """a_d = 1 + #{p-smooth e in (B, L] whose largest divisor <= B is d}.  For every up-set U of the
    lattice, A_low(U) = sum_{d in U} a_d <= A(U) = #(up-closure(U) cap [1, L]) (if the owner of e is in U,
    e is in the up-closure)."""
    sd = lat.sd
    B, L = lat.Bm, sd.L
    a = np.ones(len(lat.nodes), dtype=np.int64)
    sm = [int(e) for e in sd.smooth_sorted if B < e <= L]
    for e in sm:
        # largest divisor of e that is <= B
        best = 1
        # enumerate divisors of e by trial over lattice nodes is too slow; use factorisation
        f = []
        n = e
        for q in lat.qs:
            k = 0
            while n % q == 0:
                n //= q
                k += 1
            if k:
                f.append((q, k))
        divs = [1]
        for q, k in f:
            divs = [d * q ** i for d in divs for i in range(k + 1)]
        best = max(d for d in divs if d <= B)
        a[lat.idx[best]] += 1
    return a


def closure_weighted(lat, single, groups, w_num, den):
    """max over lattice up-sets U of  sum_{d in U} w_num[d]/den - H(U)  (exact, integer capacities)."""
    G = nx.DiGraph()
    n = len(lat.nodes)
    INF = 10 ** 15
    total = 0
    for k in range(n):
        c = int(w_num[k])
        tcap = int(den * single[k])
        if c > 0:
            G.add_edge('S', k, capacity=c)
            total += c
        elif c < 0:
            tcap += -c
        if tcap:
            G.add_edge(k, 'T', capacity=tcap)
        for (j, ch) in lat.children[k]:
            G.add_edge(k, ch, capacity=INF)
    for gi, (key, c) in enumerate(groups.items()):
        g = ('g', gi)
        G.add_edge(g, 'T', capacity=int(den * c))
        for k in key:
            G.add_edge(k, g, capacity=INF)
    if 'S' not in G:
        return Fraction(0), []
    if 'T' not in G:
        G.add_node('T')
    cut, (Sside, Tside) = nx.minimum_cut(G, 'S', 'T', flow_func=nx.algorithms.flow.boykov_kolmogorov)
    val = Fraction(total - cut, den)
    U = sorted(k for k in Sside if isinstance(k, (int, np.integer)))
    return val, U


def full_allowance_ratio(lat, single, groups, aown, maxit=30):
    """Dinkelbach for rho_low = max_U (S + A_low - H)/A_low over nonempty lattice up-sets
    (a lower bound for the HANDOFF-style full-allowance ratio E/A; (M) fails iff some U has rho > 1)."""
    lam = Fraction(-10 ** 6)
    best = None
    for it in range(maxit):
        num, den = lam.numerator, lam.denominator
        w = den * lat.s + (den - num) * aown       # den*(s + (1-lam) a)
        val, U = closure_weighted(lat, single, groups, w, den)
        if val <= 0 or not U:
            break
        c = upset_counts(lat, single, groups, U)
        Alow = int(sum(aown[k] for k in U))
        newlam = Fraction(c['S'] + Alow - c['H'], Alow)
        best = (U, c, Alow)
        if newlam <= lam:
            break
        lam = newlam
    return lam, best


def upset_full_counts(sd, gens, mw):
    """exact counts for the up-set generated by gens (ints <= B) in a window with smooth parts mw (python ints
    or capped array - divisibility needs exact values, so pass exact python ints for m > cap)."""
    L = sd.L
    gens = sorted(set(int(g) for g in gens))
    S = 0
    A = 0
    for u in range(1, L + 1):
        m = int(sd.mp[u])
        inU = any(m % g == 0 for g in gens)
        if not inU:
            continue
        if sd.smooth[u]:
            A += 1
        else:
            S += 1
    H = sum(1 for m in mw if any(int(m) % g == 0 for g in gens))
    return dict(S=S, A=A, H=H, D=H - S, E=S + A - H)


def biased_ratio(lat, single, groups, aown, mu, maxit=30):
    """Dinkelbach for max_U R_mu(U) = (S + A_low - H + mu (S - A_low)) / A_low  (mu >= 0 biases the
    worst up-set towards S >= A_low, away from the near-vacuous up-sets).  Returns the optimal U
    with its exact counts; rho_low(U) = (S + A_low - H)/A_low is what is reported."""
    mu = Fraction(mu)
    lam = Fraction(-10 ** 6)
    best = None
    for it in range(maxit):
        # weights (1+mu) s + (1 - lam - mu) a, scaled to integers
        den = lam.denominator * mu.denominator
        w = (den + den * mu) * lat.s + (den - den * lam - den * mu) * aown
        w = np.array([int(v) for v in w], dtype=object)
        val, U = closure_weighted(lat, single, groups, w, den)
        if val <= 0 or not U:
            break
        c = upset_counts(lat, single, groups, U)
        Alow = int(sum(aown[k] for k in U))
        newlam = Fraction(c['S'] + Alow - c['H'], Alow) + mu * Fraction(c['S'] - Alow, Alow)
        best = (U, c, Alow)
        if newlam <= lam:
            break
        lam = newlam
    return lam, best
