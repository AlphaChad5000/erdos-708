"""Adversarial search for the threshold-2 hinge inequality (H_2):

   LHS(z) = sum_{k <= M} (w(k) - 2)^+   <=   RHS(z, I) = sum_{b in I} (w(b) - 1)^+,
   w = sum_q z_q v_q (with multiplicity), 0 <= z_q <= 1, I = M consecutive positive integers.

Window model as for (M): for each prime q in the support, offset a_q, E_q = least E with q^E >= M,
v_q at position i is v_q(i - a_q) (centre: exactly E_q); realised by x+1 == q^E - a_q mod q^(E+1).
Smaller valuations only lower RHS, so the adversary loses nothing.

Normalised margin (analogue of E/A for (M)):  GAIN(z) = RHS([1,M]) - LHS = sum_k min(1,(w(k)-1)^+)
is the margin of the initial segment, and
   rho_H = (RHS([1,M]) - RHS(I)) / GAIN = 1 - Delta/GAIN,   Delta = RHS(I) - LHS,
is the fraction of that margin that the window I uses up.  (H_2) fails iff rho_H > 1.
(LHS/RHS is also recorded, but it tends to 1 for trivial reasons when w is large.)

Alternating optimisation, objective rho_H (Dinkelbach for the weight step):
  window step: for each prime, exact RHS for all candidate offsets at once (residue classes);
  weight step: for each prime, exact 1-D maximisation of LHS - R*RHS over z_q in [0,1]
               (piecewise linear: evaluated at every breakpoint);
  kicks on weights and offsets; several weight families as starts.
A claimed violation is re-verified with exact rational weights on the actual integers x+1..x+M.

  python h2_search.py M FAMILY SECONDS SEED LOGFILE [gain|lr]
FAMILY in: hs, half, onetiny, rand, band, ramp, band01, mix
"""
import json
import math
import random
import sys
import time
from fractions import Fraction

import numpy as np

import mlib

OBJ = 'gain'


class H2State:
    def __init__(self, M, z):
        """z: dict prime -> weight (only primes <= M with z > 0 matter)."""
        self.M = M
        self.qs = [q for q in sorted(z) if q <= M]
        self.z = np.array([z[q] for q in self.qs], dtype=np.float64)
        self.nq = len(self.qs)
        self.E = [mlib.Eq(q, M) for q in self.qs]
        self.nc = [mlib.ncand(q, M) for q in self.qs]
        # k side: valuations of k = 1..M for each support prime (sparse: list of (indices, vals))
        k = np.arange(1, M + 1, dtype=np.int64)
        self.kv = []
        for q in self.qs:
            v = np.zeros(M, dtype=np.int8)
            qk = q
            while qk <= M:
                v[qk - 1::qk] += 1
                qk *= q
            nz = np.nonzero(v)[0]
            self.kv.append((nz, v[nz].astype(np.float64)))
        self.wk = np.zeros(M)
        for j in range(self.nq):
            nz, vv = self.kv[j]
            self.wk[nz] += self.z[j] * vv
        # window side
        self.pos = np.arange(M, dtype=np.int64)
        self.a = [0] * self.nq
        self.pat = []
        self.V = []   # per prime: valuation column (int8)
        for j, q in enumerate(self.qs):
            t = np.arange(-(self.nc[j] - 1), M, dtype=np.int64)
            self.pat.append(mlib.vq_of(t, q, self.E[j]))
        self.wb = np.zeros(M)
        for j in range(self.nq):
            col = self.column(j, self.a[j])
            self.V.append(col.copy())
            self.wb += self.z[j] * col

    def column(self, j, a):
        o = self.nc[j] - 1 - a
        return self.pat[j][o: o + self.M]

    def set_offset(self, j, a):
        col = self.column(j, a)
        self.wb += self.z[j] * (col.astype(np.float64) - self.V[j])
        self.V[j] = col.copy()
        self.a[j] = a

    def set_weight(self, j, zj):
        dz = zj - self.z[j]
        nz, vv = self.kv[j]
        self.wk[nz] += dz * vv
        self.wb += dz * self.V[j]
        self.z[j] = zj

    def recompute(self):
        self.wk[:] = 0
        for j in range(self.nq):
            nz, vv = self.kv[j]
            self.wk[nz] += self.z[j] * vv
        self.wb[:] = 0
        for j in range(self.nq):
            self.wb += self.z[j] * self.V[j]

    def lhs(self):
        return float(np.maximum(self.wk - 2, 0).sum())

    def rhs(self):
        return float(np.maximum(self.wb - 1, 0).sum())

    def copy(self):
        s = H2State.__new__(H2State)
        for k, v in self.__dict__.items():
            setattr(s, k, v)
        s.z = self.z.copy()
        s.wk = self.wk.copy()
        s.wb = self.wb.copy()
        s.a = list(self.a)
        s.V = [c.copy() for c in self.V]
        return s


def window_step(st, rng, order=None):
    """for each prime choose the offset minimising RHS (exact over all candidates)."""
    if order is None:
        order = list(range(st.nq))
        rng.shuffle(order)
    M = st.M
    for j in order:
        zq = st.z[j]
        if zq <= 0:
            continue
        q, E, nc = st.qs[j], st.E[j], st.nc[j]
        rest = st.wb - zq * st.V[j]
        F = [np.maximum(rest + k * zq - 1, 0) for k in range(E + 1)]
        cands = np.arange(nc, dtype=np.int64)
        tot = np.full(nc, F[0].sum())
        qk = 1
        for k in range(1, E):
            qk *= q
            G = np.bincount(st.pos % qk, weights=F[k] - F[k - 1], minlength=qk)
            tot += G[cands % qk]
        tot[:M] += F[E] - F[E - 1]
        best = tot.min()
        ties = np.nonzero(tot <= best + 1e-9)[0]
        if st.a[j] in set(ties.tolist()):
            continue
        a = int(ties[rng.randrange(len(ties))])
        st.set_offset(j, a)


def pl_max(c, a, b, lo=0.0, hi=1.0):
    """maximise g(z) = sum_j c_j (a_j + b_j z)^+ (b_j > 0) over [lo, hi]; returns (zbest, gbest)."""
    if len(c) == 0:
        return lo, 0.0
    zj = -a / b
    o = np.argsort(zj)
    zs = zj[o]
    ca = np.concatenate([[0.0], np.cumsum((c * a)[o])])
    cb = np.concatenate([[0.0], np.cumsum((c * b)[o])])
    pts = np.concatenate([[lo, hi], zs[(zs > lo) & (zs < hi)]])
    n_act = np.searchsorted(zs, pts, side='left')
    vals = ca[n_act] + pts * cb[n_act]
    k = int(np.argmax(vals))
    return float(pts[k]), float(vals[k])


def weight_step(st, rng, lam, order=None, zmax=1.0):
    """coordinate ascent on  N - lam*GAIN = (1-lam) RHS_init - RHS_I + lam LHS."""
    if order is None:
        order = list(range(st.nq))
        rng.shuffle(order)
    for j in order:
        nz, vv = st.kv[j]
        zq = st.z[j]
        gk = st.wk[nz] - zq * vv           # weight of k without q
        col = st.V[j]
        bi = np.nonzero(col)[0]
        alpha = st.wb[bi] - zq * col[bi]
        beta = col[bi].astype(np.float64)
        nk, nb = len(nz), len(bi)
        if OBJ == 'gain':
            c = np.concatenate([np.full(nk, lam), np.full(nk, 1.0 - lam), -np.ones(nb)])
            a = np.concatenate([gk - 2, gk - 1, alpha - 1])
            b = np.concatenate([vv, vv, beta])
        else:   # 'lr': LHS - lam * RHS_I
            c = np.concatenate([np.ones(nk), -lam * np.ones(nb)])
            a = np.concatenate([gk - 2, alpha - 1])
            b = np.concatenate([vv, beta])
        zb, vb = pl_max(c, a, b, 0.0, zmax)
        # value at current z
        vcur = float((c * np.maximum(a + b * zq, 0)).sum())
        if vb > vcur + 1e-12:
            st.set_weight(j, zb)


def rhs_init(st):
    return float(np.maximum(st.wk - 1, 0).sum())


def ratio(st):
    """OBJ 'gain': rho_H = (RHS_init - RHS_I)/GAIN, GAIN = RHS_init - LHS.  OBJ 'lr': LHS/RHS_I."""
    if OBJ == 'lr':
        r = st.rhs()
        return st.lhs() / r if r > 0 else 0.0
    ri = rhs_init(st)
    g = ri - st.lhs()
    if g <= 1e-12:
        return -1e9
    return (ri - st.rhs()) / g


def init_weights(M, fam, rng):
    ps = mlib.primes_upto(M)
    z = {}
    if fam == 'hs':
        p = rng.choice([q for q in ps if 19 <= q <= max(23, M // 20)] or [19])
        c = rng.choice([0.02, 0.05, 0.1, 0.2, 0.35, 0.5])
        for q in ps:
            z[q] = min(1.0, c * math.log(q) / math.log(p)) if q < p else 1.0
    elif fam == 'half':
        Q = rng.choice([30, 100, 300, 1000, M])
        d = rng.choice([0.0, 0.01, 0.05, 0.1, -0.05])
        for q in ps:
            if q <= Q:
                z[q] = min(1.0, max(0.0, 0.5 + d))
    elif fam == 'onetiny':
        f = rng.choice([0.2, 0.4, 0.6, 0.8])
        eps = rng.choice([0.01, 0.05, 0.1])
        Q = rng.choice([100, 1000, M])
        for q in ps:
            if q <= Q:
                z[q] = 1.0 if rng.random() < f else eps
    elif fam == 'rand':
        Q = rng.choice([50, 200, 1000, M])
        for q in ps:
            if q <= Q:
                z[q] = rng.random()
    elif fam == 'band':
        P0 = rng.choice([q for q in ps if q >= 19][:60] or [19])
        P1 = rng.choice([P0 * 3, P0 * 10, M])
        c = rng.choice([0.05, 0.2, 0.5, 0.7])
        for q in ps:
            if q < P0:
                z[q] = c
            elif q <= P1:
                z[q] = 1.0
    elif fam == 'ramp':
        Q = rng.choice([100, 1000, M])
        beta = rng.choice([0.25, 0.5, 1.0, 2.0])
        for q in ps:
            if q <= Q:
                z[q] = min(1.0, (q / Q) ** beta + 0.01)
    elif fam == 'band01':
        # weight ~1 on all primes of a band (a, b] with sum 1/p between 0.9 and 1.4 (the open 0/1 regime
        # of Section 9.4), perturbed; small weights elsewhere
        lo = rng.choice([q for q in ps if 5 <= q <= max(7, M // 50)] or [5])
        target = rng.uniform(0.9, 1.4)
        s, band = 0.0, []
        for q in ps:
            if q > lo and s < target:
                band.append(q)
                s += 1.0 / q
        eps = rng.choice([0.0, 0.0, 0.02, 0.1])
        top = rng.choice([1.0, 1.0, 0.9, 0.75])
        for q in ps:
            if q in band:
                z[q] = top
            elif eps > 0:
                z[q] = eps
    elif fam == 'mix':
        return init_weights(M, rng.choice(['hs', 'half', 'onetiny', 'rand', 'band', 'ramp', 'band01']), rng)
    # always include a prime >= 19 with positive weight (else Theorem H/H' already proves (H_2))
    if not any(q >= 19 and z.get(q, 0) > 0 for q in z):
        z[19] = 0.5
    return {q: v for q, v in z.items() if v > 0}, fam


def optimise(st, rng, secs, t0):
    lam = ratio(st)
    best = (lam, None)
    it = 0
    while time.time() - t0 < secs:
        it += 1
        window_step(st, rng)
        st.recompute()
        lam = ratio(st)
        weight_step(st, rng, lam)
        st.recompute()
        new = ratio(st)
        if new <= lam + 1e-10:
            break
    return ratio(st)


def exact_check(st, D=10 ** 6):
    """exact (rational) re-evaluation on the actual integers x+1..x+M for weights rounded to 1/D."""
    zr = {q: Fraction(round(float(zq) * D), D) for q, zq in zip(st.qs, st.z) if round(float(zq) * D) > 0}
    zr = {q: min(v, Fraction(1)) for q, v in zr.items()}
    M = st.M
    qs = sorted(zr)
    jmap = {q: j for j, q in enumerate(st.qs)}
    res = []
    for q in qs:
        j = jmap[q]
        E = st.E[j]
        mod = q ** (E + 1)
        res.append(((q ** E - st.a[j]) % mod, mod))
    r, Mod = mlib.crt(res)
    x = (r if r > 0 else Mod) - 1
    lhs = Fraction(0)
    for k in range(1, M + 1):
        w = Fraction(0)
        n = k
        for q in qs:
            if q > n:
                break
            while n % q == 0:
                n //= q
                w += zr[q]
        if w > 2:
            lhs += w - 2
    rhs = Fraction(0)
    for i in range(M):
        n = x + 1 + i
        w = Fraction(0)
        for q in qs:
            while n % q == 0:
                n //= q
                w += zr[q]
        if w > 1:
            rhs += w - 1
    return lhs, rhs, x, zr


def main():
    global OBJ
    M, fam, secs, seed, logf = int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    if len(sys.argv) > 6:
        OBJ = sys.argv[6]
    rng = random.Random(seed)
    t0 = time.time()
    best = None
    nst = 0
    while time.time() - t0 < secs:
        z, famused = init_weights(M, fam, rng)
        st = H2State(M, z)
        # random initial offsets
        for j in range(st.nq):
            st.set_offset(j, rng.randrange(st.nc[j]))
        st.recompute()
        nst += 1
        tl = min(secs - (time.time() - t0), max(5.0, secs / 6))
        t1 = time.time()
        r = optimise(st, rng, tl, t1)
        # iterated: kicks
        while time.time() - t1 < tl:
            s2 = st.copy()
            for j in rng.sample(range(s2.nq), min(s2.nq, rng.choice([1, 3, 10]))):
                if rng.random() < 0.5:
                    s2.set_offset(j, rng.randrange(s2.nc[j]))
                else:
                    s2.set_weight(j, min(1.0, max(0.0, s2.z[j] + rng.uniform(-0.3, 0.3))))
            s2.recompute()
            r2 = optimise(s2, rng, tl, t1)
            if r2 > r:
                st, r = s2, r2
        if best is None or r > best[0]:
            best = (r, st.copy(), famused)
    r, st, famused = best
    lhs, rhs = st.lhs(), st.rhs()
    sup = [(int(q), round(float(zq), 4)) for q, zq in zip(st.qs, st.z) if zq > 0]
    rec = dict(M=M, family=fam, objective=OBJ, start_family=famused, ratio=r, lhs=lhs, rhs=rhs, delta=rhs - lhs, nstarts=nst,
               support_size=len(sup), weights_first=sup[:40], n_weight_one=sum(1 for _, v in sup if v >= 0.999),
               max_prime_pos=max([q for q, v in sup] or [0]), seed=seed, secs=secs)
    rec['rhs_init'] = rhs_init(st)
    rec['gain'] = rec['rhs_init'] - lhs
    rec['lhs_over_rhs'] = lhs / rhs if rhs > 0 else None
    if r > 0.999 or lhs > rhs - 1e-9:
        el, er, x, zr = exact_check(st)
        rec['exact'] = dict(lhs=str(el), rhs=str(er), x=str(x), violated=bool(el > er))
        print('!!! CHECK', rec['exact'], flush=True)
    print('M=%d fam=%s obj=%s best objective=%.4f (LHS=%.2f RHS=%.2f Delta=%.2f GAIN=%.2f LHS/RHS=%.3f) support=%d (weight-1 primes %d, fractional %d) start=%s starts=%d' % (
        M, fam, OBJ, r, lhs, rhs, rhs - lhs, rec['gain'], lhs / max(rhs, 1e-12), len(sup), rec['n_weight_one'],
        sum(1 for _, v in sup if 0.001 < v < 0.999), famused, nst), flush=True)
    rec['weights'] = [(q, float(zq)) for q, zq in zip(st.qs, st.z) if zq > 0]
    rec['offsets'] = [(q, int(a)) for q, a, zq in zip(st.qs, st.a, st.z) if zq > 0]
    with open(logf, 'a') as f:
        f.write(json.dumps(rec) + '\n')


if __name__ == '__main__':
    main()
