"""Proposition T: adversarial search for weights and windows that make (*) or Case B tight.

Windows at arbitrary positions are described by offsets (CRT): for a prime q <= sqrt(M) an offset
o_q mod q^E (E least with q^E > M) and v_q(t) = #{1<=e<=E : t == o_q mod q^e} at position t of the
window; for sqrt(M) < q <= M an offset mod q and v_q in {0,1} (a multiple of q^2 can always be kept
out of the window, and keeping it out only lowers the right side). Primes > M get z = 0 (they only
raise the right side). Every such configuration is realised by some x >= 0 (CRT), and every real
window is dominated by one of them (for the weight restricted to primes <= M).

Alternating search: (1) for fixed z, coordinate descent on the offsets minimising
RHS = sum_t (w(t)-1)^+ (or, in mode B, the (p,1) inner sum T(p,1)); (2) for the fixed window,
coordinate ascent on z (grid of 21 values per coordinate plus local moves) maximising
ratio = LHS / RHS, LHS = sum_{k<=M, Omega(k)=3} (w(k)-2)^+ (mode star) or B_p(M) (mode B).
usage: python propT_adv.py MODE SEED BUDGET_SECONDS     (MODE: star | B)
"""
import sys, time
import numpy as np
from common16 import primes_upto, factor_trial

MODE = sys.argv[1]
SEED = int(sys.argv[2])
BUDGET = float(sys.argv[3])
rng = np.random.default_rng(SEED)
LOG = open(f"propT_adv_{MODE}_{SEED}.log", "w")


def log(*a):
    s = " ".join(str(v) for v in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


def ellv(s, z):
    return np.maximum(s + z - 1.0, 0.0) - np.maximum(s - 1.0, 0.0)


class Inst:
    def __init__(self, M, pB=None):
        self.M = M
        self.ps = [q for q in primes_upto(M)]
        self.pi = {q: i for i, q in enumerate(self.ps)}
        self.mod = []
        self.E = []
        for q in self.ps:
            if q * q <= M:
                E = 1
                while q ** E <= M:
                    E += 1
                self.E.append(E)
                self.mod.append(q ** E)
            else:
                self.E.append(1)
                self.mod.append(q)
        k3 = []
        for k in range(8, M + 1):
            f = factor_trial(k)
            if len(f) == 3:
                k3.append(f)
        self.k3 = np.array(k3, dtype=np.int64).reshape(-1, 3)
        self.i1 = np.array([self.pi[r] for r in self.k3[:, 0]], dtype=np.int64)
        self.i2 = np.array([self.pi[r] for r in self.k3[:, 1]], dtype=np.int64)
        self.i3 = np.array([self.pi[r] for r in self.k3[:, 2]], dtype=np.int64)
        self.t = np.arange(M)
        self.pB = pB

    def V(self, idx, o):
        q = self.ps[idx]
        v = np.zeros(self.M)
        qe = q
        for e in range(1, self.E[idx] + 1):
            st = o % qe
            if st < self.M:
                v[st::qe] += 1
            qe *= q
        return v

    def Vmat(self, idx):
        q = self.ps[idx]
        m = self.mod[idx]
        o = np.arange(m)
        tt = self.t[None, :]
        out = np.zeros((m, self.M))
        qe = q
        for e in range(1, self.E[idx] + 1):
            out += ((tt - o[:, None]) % qe == 0)
            qe *= q
        return out

    def lhs(self, z):
        if MODE == "star":
            w = z[self.i1] + z[self.i2] + z[self.i3]
            return np.maximum(w - 2.0, 0.0).sum()
        p = self.pB
        ip = self.pi[p]
        m = (self.i2 == ip) & (self.i1 < ip)
        return ellv(z[self.i1[m]], z[ip]).sum()

    def rhs_from(self, Vs, z):
        if MODE == "star":
            w = (z[:, None] * Vs).sum(axis=0)
            return np.maximum(w - 1.0, 0.0).sum()
        ip = self.pi[self.pB]
        wlt = (z[:ip, None] * Vs[:ip]).sum(axis=0)
        mult = Vs[ip] >= 1
        return ellv(wlt[mult], z[ip]).sum()


def descend_offsets(inst, z, offs, Vs, passes=4):
    n = len(inst.ps)
    rel = range(n) if MODE == "star" else range(inst.pi[inst.pB] + 1)
    for _ in range(passes):
        changed = False
        for idx in rng.permutation(list(rel)):
            if z[idx] == 0:
                continue
            Vm = inst.Vmat(idx)
            if MODE == "star":
                w_minus = (z[:, None] * Vs).sum(axis=0) - z[idx] * Vs[idx]
                vals = np.maximum(w_minus[None, :] + z[idx] * Vm - 1.0, 0.0).sum(axis=1)
            else:
                ip = inst.pi[inst.pB]
                if idx == ip:
                    wlt = (z[:ip, None] * Vs[:ip]).sum(axis=0)
                    vals = ((Vm >= 1) * ellv(wlt[None, :], z[ip])).sum(axis=1)
                else:
                    wlt_m = (z[:ip, None] * Vs[:ip]).sum(axis=0) - z[idx] * Vs[idx]
                    mult = Vs[ip] >= 1
                    vals = (ellv(wlt_m[None, :] + z[idx] * Vm, z[ip]) * mult[None, :]).sum(axis=1)
            o2 = int(np.argmin(vals))
            if vals[o2] < vals[offs[idx]] - 1e-12:
                offs[idx] = o2
                Vs[idx] = inst.V(idx, o2)
                changed = True
        if not changed:
            break
    return offs, Vs


def ascend_z(inst, z, Vs, rounds=3):
    grid = np.linspace(0, 1, 21)
    n = len(inst.ps)
    rel = list(range(n)) if MODE == "star" else list(range(inst.pi[inst.pB] + 1))

    def ratio(zz):
        L = inst.lhs(zz)
        R = inst.rhs_from(Vs, zz)
        if L <= 1e-12:
            return 0.0
        return L / R if R > 1e-12 else np.inf

    best = ratio(z)
    for _ in range(rounds):
        improved = False
        for idx in rng.permutation(rel):
            cur = z[idx]
            cands = np.unique(np.clip(np.concatenate((grid, cur + rng.normal(0, 0.05, 5))), 0, 1))
            for g in cands:
                z[idx] = g
                r = ratio(z)
                if r > best + 1e-12:
                    best = r
                    cur = g
                    improved = True
            z[idx] = cur
        if not improved:
            break
    return z, best


t0 = time.time()
best_overall = (0.0, None)
n_runs = 0
while time.time() - t0 < BUDGET:
    M = int(rng.choice([8, 12, 16, 20, 24, 27, 30, 36, 40, 48, 54, 60, 72, 80, 96, 100, 120, 150, 180, 200]))
    pB = None
    if MODE == "B":
        cand = [q for q in primes_upto(M) if q >= 3 and 2 * q * q <= M]
        if not cand:
            continue
        pB = int(rng.choice(cand))
    inst = Inst(M, pB)
    n = len(inst.ps)
    # starting weight
    st = rng.integers(0, 4)
    if st == 0:
        z = rng.random(n)
    elif st == 1:
        z = (rng.random(n) < 0.5).astype(float)
    elif st == 2:
        z = np.ones(n)
    else:
        z = np.clip(0.5 + 0.5 * rng.random(n), 0, 1) * (rng.random(n) < 0.7)
    if MODE == "B":
        z[inst.pi[pB] + 1:] = 0.0
    offs = [int(rng.integers(0, m)) for m in inst.mod]
    Vs = np.array([inst.V(i, offs[i]) for i in range(n)])
    r = 0.0
    for rnd in range(4):
        offs, Vs = descend_offsets(inst, z, offs, Vs)
        z, r = ascend_z(inst, z, Vs)
    # final: re-descend offsets for the final z and recompute the ratio honestly
    offs, Vs = descend_offsets(inst, z, offs, Vs)
    L = inst.lhs(z)
    R = inst.rhs_from(Vs, z)
    r = L / R if R > 1e-12 else (np.inf if L > 1e-12 else 0.0)
    n_runs += 1
    if r > best_overall[0]:
        zs = {inst.ps[i]: round(float(z[i]), 4) for i in range(n) if z[i] > 0}
        best_overall = (r, dict(M=M, p=pB, LHS=L, RHS=R, z=zs if len(zs) <= 30 else f"{len(zs)} primes"))
        log(f"[{time.time() - t0:.0f}s] new best ratio {r:.5f}", best_overall[1])
    if r > 1 + 1e-9:
        log("VIOLATION", r, M, pB)
log(f"runs {n_runs}, best ratio {best_overall}")
log(f"time {time.time() - t0:.0f}s")
LOG.close()
