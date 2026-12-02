"""
directions/search.py -- worst per-group loss of Theorem G's Step 3 over weight directions.

usage: python search.py p L delta mode [seed]
  mode = fixed : a fixed list of coefficient patterns c (below), each scanned over angles
                 (A, B) = (cos th, sin th), i.e. zt_q = A log q + B c_q, and over window splits.
  mode = climb : random local search over patterns c_q in {-1, 0, 1, 2}, starting from the best fixed one.
Output: one JSON line per (pattern, split): the angle with the largest loss/n, its rho, the largest
deficiency share frac = max_t (S - H)/S, and the same numbers for the pure log direction (th = 0).
Only n >= (pL/8)^(1/3) is allowed (the size of A must be compatible with M = pL < 8 n^3).
"""
import sys, math, json, time
import numpy as np
from dirlib import Phi, Group, worst_loss, primes_upto

SPLITS = [0.5, 0.45, 0.4, 0.3]
NANG = 41
G = 3000


def scan(g, splits, nmin, nang=NANG):
    """for each split: best angle by loss/n."""
    qs = g.qs.tolist()
    res = []
    for fa in splits:
        g.set_split(fa)
        rows = []
        cs = np.array([g.c.get(q, 0) for q in qs], dtype=float)
        lq = np.log(np.array(qs, dtype=float))
        # admissible angles: A log q + B c_q >= 0 for all q
        ths = np.linspace(0, math.pi / 2, nang)
        for th in ths:
            A, B = math.cos(th), math.sin(th)
            if A < 1e-12:
                A = 0.0
            zt = A * lq + B * cs
            if zt.min() < -1e-12 or zt.max() <= 0:
                continue
            tmax = A * g.logL + B * max(g.v.max(), 0) + 1e-9
            if tmax <= 0:
                continue
            tg = np.linspace(0, tmax * 1.0001, G)
            S, H = g.curves(A, B, tg)
            D = S - H
            with np.errstate(divide="ignore", invalid="ignore"):
                fr = np.where(S > 0, D / S, -np.inf)
            k = int(np.argmax(fr))
            wl = worst_loss(S, H, tg, zt.max(), nmin=nmin)
            rows.append(dict(th=round(float(th), 4), A=round(A, 4), B=round(B, 4), frac=float(fr[k]),
                             frac_S=float(S[k]), frac_t=float(tg[k]), **{k2: v for k2, v in wl.items()}))
        if not rows:
            continue
        best = max(rows, key=lambda r: r.get("loss_n", 0))
        bestfrac = max(rows, key=lambda r: r["frac"])
        base = [r for r in rows if r["th"] == 0]
        res.append(dict(split=fa, best=best, best_frac=dict(th=bestfrac["th"], frac=bestfrac["frac"]),
                        log=(base[0] if base else None)))
    return res


def patterns(p):
    qs = primes_upto(p - 1).tolist()
    small = [q for q in qs if q <= 13]
    mid = [q for q in qs if 17 <= q <= 47]
    big = [q for q in qs if q >= 53]
    P = {
        "log": {},
        "omega_all": {q: 1 for q in qs},
        "plus_small": {q: 1 for q in small},
        "plus_mid": {q: 1 for q in mid},
        "plus_big": {q: 1 for q in big},
        "minus_small": {q: -1 for q in small},
        "minus_big": {q: -1 for q in big},
        "minus_mid": {q: -1 for q in mid},
        "plus2": {2: 1},
        "minus2": {2: -1},
        "plus_top": {q: 1 for q in qs[-5:]},
        "minus_top": {q: -1 for q in qs[-5:]},
        "alt": {q: (1 if i % 2 == 0 else -1) for i, q in enumerate(qs) if q >= 3},
        "twice_big": {q: 2 for q in big},
    }
    return P


def run_fixed(p, L, delta):
    nmin = (p * L / 8) ** (1 / 3)
    phi = Phi(p, L)
    for name, c in patterns(p).items():
        t0 = time.time()
        g = Group(p, L, delta, c, phi=phi)
        res = scan(g, SPLITS, nmin)
        for r in res:
            print(json.dumps(dict(p=p, L="%g" % L, delta=delta, pattern=name, c={str(k): v for k, v in c.items()}, **r,
                                  secs=round(time.time() - t0, 1))), flush=True)
        del g


def run_climb(p, L, delta, seed, iters=60, start=None):
    rng = np.random.default_rng(seed)
    nmin = (p * L / 8) ** (1 / 3)
    phi = Phi(p, L)
    qs = primes_upto(p - 1).tolist()
    cur = dict(start or {})

    def score(c):
        g = Group(p, L, delta, c, phi=phi)
        res = scan(g, [0.5], nmin, nang=21)
        del g
        return max([r["best"].get("loss_n", 0) for r in res] + [0]), res

    cs, cres = score(cur)
    print(json.dumps(dict(it=0, c={str(k): v for k, v in cur.items()}, score=cs)), flush=True)
    for it in range(1, iters + 1):
        new = dict(cur)
        for _ in range(int(rng.integers(1, 4))):
            q = int(rng.choice(qs))
            new[q] = int(rng.choice([-1, 0, 1, 2]))
            if new[q] == 0:
                del new[q]
        s, res = score(new)
        acc = s > cs
        if acc:
            cur, cs, cres = new, s, res
        print(json.dumps(dict(it=it, c={str(k): v for k, v in new.items()}, score=s, accepted=acc, best=cs,
                              detail=res[0]["best"] if res else None)), flush=True)


if __name__ == "__main__":
    p = int(sys.argv[1]); L = float(sys.argv[2]); delta = float(sys.argv[3]); mode = sys.argv[4]
    if L < 2 ** 62:
        L = int(round(L))
    if mode == "fixed":
        run_fixed(p, L, delta)
    else:
        run_climb(p, L, delta, int(sys.argv[5]) if len(sys.argv) > 5 else 1)
