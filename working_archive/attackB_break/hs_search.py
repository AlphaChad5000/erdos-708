"""Adversarial window search for (HS) = Hall's condition of (M) for the up-sets {m_p > X}.

For fixed X the objective is to MINIMISE H(X) = #{b in J : m_p(b) > X}; (HS) says
H(X) >= S(X) = #{u <= L : u not p-smooth, m_p(u) > X}.  We report the fraction of the
allowance used, rho(X) = E(X)/A(X), E = S + A - H, A = #{p-smooth u in (X, L]}; (HS) fails
iff rho > 1.

Search: coordinate descent over the offsets a_q (all candidates of one prime at once,
exactly, by residue-class counting), iterated local search with random kicks, several
starts (initial segment, centred, random, common random centre).

  python hs_search.py p L t1,t2,... SECONDS_PER_TARGET SEED [LOGFILE]
"""
import json
import math
import random
import sys
import time

import numpy as np

import mlib

EPS = 1e-9
SINGLE = True   # optimise one threshold X (the smooth X nearest L/t) per target


def cand_H(win, j, logXs):
    """H_X(a) for all candidate offsets a of prime index j and all thresholds logXs."""
    q = win.qs[j]
    E = win.E[j]
    nc = win.nc[j]
    c = win.logq[j]
    L = win.L
    rest = win.logm - win.V[:, j] * c
    cands = np.arange(nc, dtype=np.int64)
    out = np.empty((len(logXs), nc), dtype=np.int64)
    pos = win.pos
    for xi, lx in enumerate(logXs):
        diff = lx + EPS - rest
        tau = np.where(diff < 0, 0, np.floor(diff / c).astype(np.int64) + 1)
        tot = np.full(nc, int((tau == 0).sum()), dtype=np.int64)
        qk = 1
        for k in range(1, E):
            qk *= q
            sel = pos[tau == k]
            if len(sel):
                C = np.bincount(sel % qk, minlength=qk)
                tot += C[cands % qk]
        # k = E : only the centre itself (a < L) has valuation >= E
        tot[:L] += (tau == E)
        out[xi] = tot
    return out


def objective_from_H(Hmat, EX0, A):
    """rho for each candidate = max over the thresholds of (EX0 - H)/A."""
    return ((EX0[:, None] - Hmat) / A[:, None]).max(axis=0)


def eval_window(win, sd, idx):
    lx = np.log(sd.Xs[idx].astype(np.float64))
    H = (win.logm[None, :] > lx[:, None] + EPS).sum(axis=1)
    return float(((sd.EX0[idx] - H) / sd.A_of_X[idx]).max())


def descend(win, sd, idx, rng, max_sweeps=50, tol=1e-12):
    lx = np.log(sd.Xs[idx].astype(np.float64))
    EX0 = sd.EX0[idx].astype(np.float64)
    A = sd.A_of_X[idx].astype(np.float64)
    cur = eval_window(win, sd, idx)
    for sw in range(max_sweeps):
        improved = False
        order = list(range(win.nq))
        rng.shuffle(order)
        for j in order:
            Hm = cand_H(win, j, lx)
            obj = objective_from_H(Hm, EX0, A)
            best = obj.max()          # the current offset is a candidate, so best >= cur
            if best > cur + tol:
                improved = True
            ties = np.nonzero(obj >= best - tol)[0]
            a = int(ties[rng.randrange(len(ties))])
            if a != win.a[j]:
                win.set_offset(j, a)
            cur = best
        if not improved:
            break
    win.recompute_logm()
    return eval_window(win, sd, idx)


def full_eval(win, sd, p):
    m = win.smooth_parts_capped(sd.B + 1)
    out = {}
    for name, (tmin, tmax) in {'all': (None, None), 'band': (p, 5000)}.items():
        s = mlib.hs_summary(sd, m, tmin, tmax)
        out[name] = s
    return out


def starts(p, L, rng):
    yield 'init', mlib.initial_segment_offsets(p, L)
    yield 'centred', mlib.centred_offsets(p, L, L // 2)
    yield 'rand', mlib.random_offsets(p, L, rng)
    c = rng.randrange(L)
    yield 'common', mlib.centred_offsets(p, L, c)
    while True:
        r = rng.random()
        if r < 0.35:
            yield 'rand', mlib.random_offsets(p, L, rng)
        elif r < 0.6:
            # k clusters: every prime's centre on one of k random points
            k = rng.choice([2, 3, 4, 6])
            pts = [rng.randrange(L) for _ in range(k)]
            yield 'kclust%d' % k, [pts[rng.randrange(k)] for _ in mlib.primes_below(p)]
        else:
            # clustered centres: each prime's centre near a common point
            c = rng.randrange(L)
            spread = rng.choice([0, 1, 3, 10, 30, 100])
            offs = []
            for q in mlib.primes_below(p):
                a = min(max(0, c + rng.randint(-spread, spread)), L - 1)
                offs.append(a)
            yield 'cluster%d' % spread, offs


def kick(win, rng, L):
    k = rng.choice([1, 1, 2, 2, 3, 4])
    js = rng.sample(range(win.nq), min(k, win.nq))
    for j in js:
        r = rng.random()
        if r < 0.4:
            a = rng.randrange(win.nc[j])
        elif r < 0.8:
            # move the centre of q onto the centre of another prime (alignment)
            other = win.a[rng.randrange(win.nq)]
            a = other if other < win.nc[j] else rng.randrange(win.nc[j])
        else:
            a = min(max(0, win.a[j] + rng.randint(-5, 5)), win.nc[j] - 1)
        win.set_offset(j, a)


def run_target(p, L, t, secs, rng, sd, base_win, single=False):
    """maximise rho at the thresholds X ~ L/t (single=True: only the smooth X nearest L/t)."""
    X0 = L / t
    idx = np.nonzero((sd.Xs >= X0 / 1.12) & (sd.Xs <= X0 * 1.12) & (sd.A_of_X > 0))[0]
    if single:
        idx = np.array([int(np.argmin(np.abs(sd.Xs - X0)))])
    if len(idx) == 0:
        k = int(np.argmin(np.abs(np.log(sd.Xs / X0))))
        idx = np.array([k])
    if len(idx) > 6:
        idx = idx[np.linspace(0, len(idx) - 1, 6).round().astype(int)]
    t0 = time.time()
    best = (-1e9, None, None)
    nstarts = 0
    gen = starts(p, L, rng)
    while time.time() - t0 < secs:
        name, offs = next(gen)
        nstarts += 1
        win = base_win.copy()
        for j, a in enumerate(offs):
            win.set_offset(j, a)
        win.recompute_logm()
        val = descend(win, sd, idx, rng)
        # iterated local search
        stall = 0
        while stall < 8 and time.time() - t0 < secs:
            w2 = win.copy()
            kick(w2, rng, L)
            w2.recompute_logm()
            v2 = descend(w2, sd, idx, rng)
            if v2 > val + 1e-12:
                win, val, stall = w2, v2, 0
            elif v2 >= val - 1e-12:
                win, stall = w2, stall + 1
            else:
                stall += 1
        if val > best[0]:
            best = (val, list(win.a), name)
    return best, nstarts, [int(sd.Xs[k]) for k in idx]


def main():
    p = int(sys.argv[1])
    L = int(sys.argv[2])
    ts = [float(v) for v in sys.argv[3].split(',')]
    secs = float(sys.argv[4])
    seed = int(sys.argv[5])
    logf = sys.argv[6] if len(sys.argv) > 6 else None
    rng = random.Random(seed)
    sd = mlib.SourceData(p, L)
    base = mlib.Window(p, L, mlib.initial_segment_offsets(p, L))
    ref = {}
    for name, offs in [('init', mlib.initial_segment_offsets(p, L)), ('centred', mlib.centred_offsets(p, L, L // 2))]:
        w = base.copy()
        for j, a in enumerate(offs):
            w.set_offset(j, a)
        ref[name] = full_eval(w, sd, p)
    for t in ts:
        if t < p or L / t < 1:
            continue
        (val, offs, sname), ns, Xt = run_target(p, L, t, secs, rng, sd, base, single=SINGLE)
        w = base.copy()
        for j, a in enumerate(offs):
            w.set_offset(j, a)
        w.recompute_logm()
        fe = full_eval(w, sd, p)
        # reference value of the centred window at the same thresholds
        cw = base.copy()
        for j, a in enumerate(mlib.centred_offsets(p, L, L // 2)):
            cw.set_offset(j, a)
        cw.recompute_logm()
        idx = np.array([list(sd.Xs).index(X) for X in Xt])
        cref = eval_window(cw, sd, idx)
        k0 = idx[0]
        mw = w.smooth_parts_capped(sd.B + 1)
        Hx = int((mw > sd.Xs[k0]).sum())
        tgt = dict(X=int(sd.Xs[k0]), H=Hx, S=int(sd.S_of_X[k0]), A=int(sd.A_of_X[k0]), Ap=int(sd.Ap_of_X[k0]),
                   D=Hx - int(sd.S_of_X[k0]), EA=(int(sd.EX0[k0]) - Hx) / max(1, int(sd.A_of_X[k0])))
        rec = dict(p=p, L=L, t=t, X_targets=Xt, rho_target=val, rho_centred_target=cref, start=sname,
                   nstarts=ns, target=tgt, full=fe, offsets=offs, seed=seed, secs=secs)
        line = json.dumps(rec)
        print('p=%d L=%d t=%g X=%d: min H=%d S=%d A=%d D=%d E/A=%.4f (centred %.4f) | worst over all X: E/A=%.4f at X=%d, min D=%d at X=%d | starts %d' % (
            p, L, t, tgt['X'], tgt['H'], tgt['S'], tgt['A'], tgt['D'], tgt['EA'], cref, fe['all']['rho_full'], fe['all']['X_full'],
            fe['all']['Dmin'], fe['all']['X_Dmin'], ns), flush=True)
        if fe['all']['rho_full'] > 1 or fe['all']['Dmin'] < 0:
            print('!!! POSSIBLE VIOLATION', line, flush=True)
        if logf:
            with open(logf, 'a') as f:
                f.write(line + '\n')


if __name__ == '__main__':
    main()
