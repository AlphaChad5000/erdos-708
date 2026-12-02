"""Greedy machinery for Statement (M) (attack C).

Statement (M): for a prime p, a length L and a window J = {x+1, ..., x+L}, the
u <= L with a prime factor >= p can be sent injectively into J, u to a multiple
of its p-smooth part m_p(u).  Class m = sources with smooth part m; it has
c_m = Phi_p(L // m) - 1 members (Phi_p(y) = number of p-rough t <= y, 1 counted)
and c_m > 0 exactly when m <= L/p.

Only divisibility of a host b by classes m <= L/p matters, so a host is
described by its *capped type*: the vector min(v_r(b), a_r) over the primes
r < p with r <= L/p, where a_r = max{k : r^k <= L/p}.  Two hosts of the same
capped type are interchangeable for every class.  The capped type of x+i
depends only on x modulo PERIOD = prod r^{a_r}.

The greedy serves the classes from the largest m to the smallest; a *rule*
decides which free hosts (types) a class takes.  maxflow() is the exact
optimum (a transport problem on classes and types).
"""
from __future__ import annotations

import math
import random
from collections import deque

import numpy as np


def primes_upto(n):
    if n < 2:
        return []
    s = bytearray([1]) * (n + 1)
    s[:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return [i for i in range(n + 1) if s[i]]


class Inst:
    """Everything that depends on (p, L) only."""

    def __init__(self, p, L):
        self.p, self.L = p, L
        small = [q for q in primes_upto(p) if q < p]
        self.small = small
        Lp = L // p
        self.Lp = Lp
        self.primes = [r for r in small if r <= Lp]
        self.k = len(self.primes)
        self.a = []
        for r in self.primes:
            a, q = 0, 1
            while q * r <= Lp:
                q *= r
                a += 1
            self.a.append(a)
        self.period = 1
        for r, a in zip(self.primes, self.a):
            self.period *= r ** a
        rough = np.ones(L + 1, dtype=bool)
        rough[0] = False
        for q in small:
            rough[q::q] = False
        rough[1] = True
        self.rough = rough
        self.Phi = np.cumsum(rough)          # Phi[y] = # p-rough t <= y, 1 counted
        # smooth numbers <= L
        smooth = np.zeros(L + 1, dtype=bool)
        rest = np.arange(L + 1)
        for q in small:
            while True:
                d = (rest % q == 0) & (rest > 0)
                if not d.any():
                    break
                rest = np.where(d, rest // q, rest)
        smooth[1:] = rest[1:] == 1
        self.smooth = smooth
        self.Psi = np.cumsum(smooth)          # Psi[y] = # p-smooth n <= y, 1 counted
        # classes: smooth m <= L/p, decreasing
        ms = [1]
        for r in self.primes:
            new = []
            for m in ms:
                q = m * r
                while q <= Lp:
                    new.append(q)
                    q *= r
            ms += new
        ms.sort(reverse=True)
        self.ms = ms
        self.C = len(ms)
        self.cdem = np.array([int(self.Phi[L // m]) - 1 for m in ms], dtype=np.int64)
        CE = np.zeros((self.C, self.k), dtype=np.int8)
        for i, m in enumerate(ms):
            for j, r in enumerate(self.primes):
                while m % r == 0:
                    m //= r
                    CE[i, j] += 1
        self.CE = CE
        self.radix = np.ones(self.k, dtype=np.int64)
        for j in range(1, self.k):
            self.radix[j] = self.radix[j - 1] * (self.a[j - 1] + 1)
        self.logp = np.array([math.log(r) for r in self.primes])
        self.r0 = [next((r for r in self.primes if m % r == 0), 1) for m in ms]
        self.index = {m: i for i, m in enumerate(ms)}
        # class-class divisibility CD[i, j] = (ms[i] | ms[j])
        self.CD = np.all(CE[None, :, :] <= CE[:, None, :], axis=2).T if self.k else np.ones((self.C, self.C), bool)

    def capped_matrix(self, x):
        """Capped exponent matrix E[i, j] for the window x+1..x+L (x a Python int)."""
        L = self.L
        E = np.zeros((L, self.k), dtype=np.int8)
        for j, (r, a) in enumerate(zip(self.primes, self.a)):
            q = 1
            for _ in range(a):
                q *= r
                off = (-(x + 1)) % q
                E[off::q, j] += 1
        return E

    def window(self, x):
        return Win(self, self.capped_matrix(x), x)

    def window_from_E(self, E, x=None):
        return Win(self, E, x)


class Win:
    """A window, grouped into capped types."""

    def __init__(self, inst, E, x=None):
        self.inst = inst
        self.x = x
        self.E = E
        key = E.astype(np.int64) @ inst.radix if inst.k else np.zeros(len(E), dtype=np.int64)
        uk, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
        self.key = uk
        self.pos_type = inv
        self.S = cnt.astype(np.int64)
        T = len(uk)
        self.T = T
        TE = np.zeros((T, inst.k), dtype=np.int8)
        TE[inv] = E
        self.TE = TE
        self.logs = TE.astype(float) @ inst.logp if inst.k else np.zeros(T)
        # divisibility matrix D[c, t]: class c divides type t
        if inst.k:
            self.D = np.all(TE[None, :, :] >= inst.CE[:, None, :], axis=2)
        else:
            self.D = np.ones((inst.C, T), dtype=bool)

    def exact_supply(self):
        """N_m: number of hosts whose capped type equals the class m (exactly).
        For m <= L/p the capped type equals m only if the true smooth part is m
        (up to primes > L/p and powers beyond the cap, which no class sees)."""
        inst = self.inst
        ckey = inst.CE.astype(np.int64) @ inst.radix
        d = dict(zip(self.key.tolist(), self.S.tolist()))
        return np.array([d.get(int(c), 0) for c in ckey], dtype=np.int64)


# ---------------------------------------------------------------- the greedy

RULES = ["small", "large", "fewfut", "futdem", "maxfut", "prot", "pressure",
         "manyfut", "maxdem", "advpress", "random", "minfut",
         "exlarge", "exmany", "exdem", "exrandom", "extarget"]
# ex*: exact type first (the type equal to the class), then the adversarial order:
#   exlarge  largest smooth part, exmany most future classes, exdem most future
#   demand, exrandom random, extarget: the hosts that lie in the up-set of the
#   future class with the smallest allowance Psi(L//m) - (intrusions so far).


def greedy(win, rule, rng=None, record=False, target=None):
    """Run the greedy with a selection rule.

    Returns dict(unserved, first_fail (class value or 0), min_margin, margins).
    margin of class m = free multiples of m when m is served, minus c_m.
    The greedy continues after a failure (serving as many as it can).
    rule 'intrude:n' : adversary aiming at class n (take multiples of n first,
    then the hosts most future classes could use).
    """
    inst = win.inst
    D = win.D
    S = win.S.copy()
    C, T = D.shape
    cdem = inst.cdem
    nfut = D.sum(axis=0).astype(np.int64)            # classes not yet processed dividing t
    dfut = (D * cdem[:, None]).sum(axis=0)          # their total demand
    unserved = 0
    first_fail = 0
    min_margin = None
    margins = [] if record else None
    taken = np.zeros((C, T), dtype=np.int64) if record else None
    tgt_mask = None
    if rule.startswith("intrude:") or rule.startswith("exint:"):
        n = int(rule.split(":")[1])
        tgt_mask = D[inst.index[n]] if n in inst.index else np.zeros(T, bool)
    for ci in range(C):
        need = int(cdem[ci])
        nfut -= D[ci]
        dfut -= D[ci] * cdem[ci]
        cand = np.nonzero(D[ci] & (S > 0))[0]
        avail = int(S[cand].sum())
        mg = avail - need
        if min_margin is None or mg < min_margin:
            min_margin = mg
        if record:
            margins.append(mg)
        if mg < 0:
            unserved += -mg
            if not first_fail:
                first_fail = inst.ms[ci]
        if rule.startswith("ex"):
            isexact = win.logs[cand] <= (float(inst.CE[ci].astype(float) @ inst.logp) if inst.k else 0.0) + 1e-9
        if avail <= need:
            take_idx = cand
            amounts = S[cand].copy()
        else:
            ls = win.logs[cand]
            if rule == "small":
                order = np.argsort(ls, kind="stable")
            elif rule == "large":
                order = np.argsort(-ls, kind="stable")
            elif rule == "fewfut":
                order = np.lexsort((ls, nfut[cand]))
            elif rule == "minfut":   # fewest future classes, ties: largest smooth part
                order = np.lexsort((-ls, nfut[cand]))
            elif rule == "manyfut":
                order = np.lexsort((ls, -nfut[cand]))
            elif rule == "futdem":
                order = np.lexsort((ls, dfut[cand]))
            elif rule == "maxdem":
                order = np.lexsort((ls, -dfut[cand]))
            elif rule == "maxfut":
                # value of the largest future class dividing t (0 if none); smallest first
                if ci + 1 < C:
                    sub = D[ci + 1 :, cand]
                    has = sub.any(axis=0)
                    firstidx = np.argmax(sub, axis=0)
                    msv = np.array(inst.ms[ci + 1 :], dtype=np.int64)
                    mx = np.where(has, msv[firstidx], 0)
                else:
                    mx = np.zeros(len(cand), dtype=np.int64)
                order = np.lexsort((ls, mx))
            elif rule == "prot":
                # protected: cofactor smooth part (capped) <= smallest prime of m
                lm = float(inst.CE[ci].astype(float) @ inst.logp) if inst.k else 0.0
                prot = (ls - lm) <= math.log(inst.r0[ci]) + 1e-9
                order = np.lexsort((ls, nfut[cand], ~prot))
            elif rule in ("pressure", "advpress"):
                # pressure of each future class = demand / free multiples
                fut = slice(ci + 1, C)
                Df = D[fut]
                freem = Df @ S
                pr = np.where(freem > 0, cdem[fut] / np.maximum(freem, 1), 10.0)
                val = pr @ Df[:, cand]
                order = np.lexsort((ls, val if rule == "pressure" else -val))
            elif rule == "random":
                order = np.array((rng or random).sample(range(len(cand)), len(cand)))
            elif rule == "exlarge":
                order = np.lexsort((-ls, ~isexact))
            elif rule == "exmany":
                order = np.lexsort((ls, -nfut[cand], ~isexact))
            elif rule == "exdem":
                order = np.lexsort((ls, -dfut[cand], ~isexact))
            elif rule == "exrandom":
                rr = np.array([(rng or random).random() for _ in range(len(cand))])
                order = np.lexsort((rr, ~isexact))
            elif rule == "extarget":
                # attack the future class with the least remaining allowance
                fut = slice(ci + 1, C)
                Df = D[fut]
                freem = Df @ S
                CDf = inst.CD[fut, fut]
                slack = freem - CDf.astype(np.int64) @ cdem[fut]
                if Df.shape[0]:
                    # restrict to future classes whose up-set meets cand
                    meets = Df[:, cand].any(axis=1)
                    sl = np.where(meets, slack, 10 ** 9)
                    tgt = int(np.argmin(sl))
                    hit = Df[tgt, cand]
                else:
                    hit = np.zeros(len(cand), bool)
                order = np.lexsort((ls, -nfut[cand], ~hit, ~isexact))
            elif rule.startswith("exint:"):
                # exact first, then the hosts in the up-set of the target class n,
                # then the hosts the most future classes could use
                order = np.lexsort((ls, -nfut[cand], ~tgt_mask[cand], ~isexact))
            elif tgt_mask is not None:
                order = np.lexsort((ls, -nfut[cand], ~tgt_mask[cand]))
            else:
                raise ValueError(rule)
            take_idx = cand[order]
            amounts = np.zeros(len(take_idx), dtype=np.int64)
            left = need
            Sv = S[take_idx]
            cs = np.cumsum(Sv)
            kcut = int(np.searchsorted(cs, need))
            amounts[:kcut] = Sv[:kcut]
            amounts[kcut] = need - (cs[kcut - 1] if kcut > 0 else 0)
        S[take_idx] -= amounts
        if record:
            taken[ci, take_idx] += amounts
    out = dict(unserved=unserved, first_fail=first_fail, min_margin=min_margin)
    if record:
        out["margins"] = margins
        out["taken"] = taken
    return out


# ---------------------------------------------------------------- exact optimum

class Dinic:
    def __init__(self, n):
        self.n = n
        self.g = [[] for _ in range(n)]

    def add(self, a, b, c):
        self.g[a].append([b, c, len(self.g[b])])
        self.g[b].append([a, 0, len(self.g[a]) - 1])

    def bfs(self, s, t):
        self.lv = [-1] * self.n
        self.lv[s] = 0
        dq = deque([s])
        while dq:
            v = dq.popleft()
            for to, c, _ in self.g[v]:
                if c > 0 and self.lv[to] < 0:
                    self.lv[to] = self.lv[v] + 1
                    dq.append(to)
        return self.lv[t] >= 0

    def dfs(self, s, t):
        # iterative DFS for one augmenting path in the level graph
        stack = [s]
        path = []
        while stack:
            v = stack[-1]
            if v == t:
                f = min(self.g[u][i][1] for u, i in path)
                for u, i in path:
                    e = self.g[u][i]
                    e[1] -= f
                    self.g[e[0]][e[2]][1] += f
                return f
            advanced = False
            while self.it[v] < len(self.g[v]):
                e = self.g[v][self.it[v]]
                if e[1] > 0 and self.lv[e[0]] == self.lv[v] + 1:
                    path.append((v, self.it[v]))
                    stack.append(e[0])
                    advanced = True
                    break
                self.it[v] += 1
            if not advanced:
                stack.pop()
                self.lv[v] = -1
                if path:
                    u, i = path.pop()
                    self.it[u] += 1
        return 0

    def maxflow(self, s, t):
        fl = 0
        while self.bfs(s, t):
            self.it = [0] * self.n
            while True:
                f = self.dfs(s, t)
                if f == 0:
                    break
                fl += f
        return fl


def maxflow(win):
    """Largest number of sources that can be served (exact).  (M) holds for the
    window iff this equals the total demand."""
    inst = win.inst
    C, T = win.D.shape
    G = Dinic(C + T + 2)
    s, t = C + T, C + T + 1
    for ci in range(C):
        G.add(s, ci, int(inst.cdem[ci]))
        for tj in np.nonzero(win.D[ci])[0]:
            G.add(ci, C + int(tj), 10 ** 9)
    for tj in range(T):
        G.add(C + tj, t, int(win.S[tj]))
    return G.maxflow(s, t)


def total_demand(inst):
    return int(inst.cdem.sum())


# ---------------------------------------------------------------- windows

def random_x(rng, bits=100):
    return rng.getrandbits(bits)


def x_from_residues(inst, res):
    """CRT: x with x = res[j] mod r_j^{a_j}."""
    x, mod = 0, 1
    for (r, a), rr in zip(zip(inst.primes, inst.a), res):
        q = r ** a
        # solve x + mod*k = rr mod q
        k = ((rr - x) * pow(mod, -1, q)) % q
        x += mod * k
        mod *= q
    return x


def hostile_x(inst, rng, ell=None, mode=0):
    """Residues chosen prime by prime so that a window of length ell (default L)
    has few elements with small smooth part; powers lifted at random.
    mode 0: increasing primes, 1: decreasing primes, 2: random order."""
    L = inst.L if ell is None else ell
    covered = np.zeros(L, dtype=np.int64)
    res = {}
    order = list(inst.primes)
    if mode == 1:
        order = order[::-1]
    elif mode == 2:
        rng.shuffle(order)
    for r in inst.small:
        if r not in inst.primes:
            continue
    for r in order:
        best, bc = 0, -1
        for o in range(r):
            c = int((covered[o::r] == 0).sum())
            if c > bc or (c == bc and rng.random() < 0.3):
                best, bc = o, c
        covered[best::r] += 1
        res[r] = best          # positions (0-based) best, best+r, ... are multiples of r
    out = []
    for r, a in zip(inst.primes, inst.a):
        q = r ** a
        # x + 1 + res[r] = 0 mod r  -> x = -1-res[r] mod r, lift randomly mod r^a
        base = (-1 - res[r]) % r
        out.append((base + r * rng.randrange(q // r)) % q)
    return x_from_residues(inst, out)


def centred_x(inst, rng, spread):
    """All residue centres within 'spread' of one random position: for each r the
    element of the window with the largest r-adic valuation (capped) sits near c."""
    L = inst.L
    c = rng.randrange(L)
    out = []
    for r, a in zip(inst.primes, inst.a):
        q = r ** a
        pos = min(L - 1, max(0, c + rng.randrange(-spread, spread + 1)))
        out.append((-1 - pos) % q)
    return x_from_residues(inst, out)
