"""
directions/validate.py -- checks of dirlib.py.
  phi    : Phi (sieve, exact Legendre, spline) against each other at random points.
  hist   : the 2-D histogram against a direct enumeration of the smooth numbers (small L).
  brute  : S(t), H(t) for half-space up-sets in non-log directions against brute force on the actual
           integers of a CRT-built centred window (real N, trial division).
  cert   : the size up-set at p = 113, L = 3e18, X = floor(L/1356) against the certified exact counts
           S = 214,941,171,975, H = 214,744,268,486 (settle_M/certify_113_3e18.log).
"""
import sys, math, time, json
import numpy as np
from dirlib import Phi, Group, smooth_hist, primes_upto


def check_phi(p, xmax, seed=1):
    rng = np.random.default_rng(seed)
    t0 = time.time()
    ph = Phi(p, xmax)
    build = time.time() - t0
    out = dict(p=p, xmax=xmax, build_s=round(build, 1), n_products=int(ph.d.size) if ph.spline is not None else 0)
    # Legendre against sieve below SIEVE_MAX
    xs = rng.integers(1, ph.smax, 200)
    worst = max(abs(ph._legendre(float(x)) - ph.cum[x]) for x in xs) if ph.spline is not None else 0
    out["legendre_vs_sieve_maxabs"] = float(worst)
    # spline against exact Legendre above SIEVE_MAX
    if ph.spline is not None:
        lx = rng.uniform(math.log(ph.smax), math.log(xmax), 300)
        xs = np.exp(lx)
        ex = np.array([ph._legendre(float(math.floor(x))) for x in xs])
        sp = ph(xs)
        rel = np.abs(sp - ex) / ex
        out["spline_vs_exact_maxrel"] = float(rel.max())
        out["spline_vs_exact_maxabs_over_sqrtx"] = float((np.abs(sp - ex) / np.sqrt(xs)).max())
    return out


def smooth_list(p, L):
    qs = primes_upto(p - 1).tolist()
    nums = [1]
    for q in qs:
        new = []
        for m in nums:
            x = m * q
            while x <= L:
                new.append(x)
                x *= q
        nums += new
    return sorted(nums)


def vfun(m, c):
    v = 0
    for q, cq in c.items():
        while m % q == 0:
            m //= q
            v += cq
    return v


def check_hist(p, L, delta, c):
    H, vmin = smooth_hist(p, math.log(L), delta, c)
    qs = primes_upto(p - 1).tolist()
    r = {q: int(round(math.log(q) / delta)) for q in qs}
    direct = {}
    # rounding can move m slightly above L into the last bins, so enumerate up to 2L and filter by bin
    for m in smooth_list(p, 2 * L):
        i, mm, v = 0, m, 0
        for q in qs:
            while mm % q == 0:
                mm //= q
                i += r[q]
                v += c.get(q, 0)
        if i <= H.shape[0] - 1:
            direct[(i, v)] = direct.get((i, v), 0) + 1
    D = np.zeros_like(H)
    for (i, v), k in direct.items():
        D[i, v - vmin] += k
    return dict(p=p, L=L, delta=delta, c=c, total=float(H.sum()), maxdiff=float(np.abs(H - D).max()))


def smooth_part(n, qs):
    m = 1
    for q in qs:
        while n % q == 0:
            n //= q
            m *= q
    return m


def check_brute(p, L, frac_a, A, B, c, delta=1e-5, nthr=12):
    qs = primes_upto(p - 1).tolist()
    N = 1
    for q in qs:
        e = int(math.ceil(math.log(L) / math.log(q))) + 1
        N *= q ** e
    a = math.floor((L - 1) * frac_a)
    a2 = L - 1 - a
    key = lambda m: A * math.log(m) + B * vfun(m, c)
    # brute force: hosts in the real window, sources in [1, L]
    hostkeys = [key(smooth_part(b, qs)) if b != N else float("inf") for b in range(N - a, N + a2 + 1)]
    srckeys = []
    for u in range(1, L + 1):
        m = smooth_part(u, qs)
        if m != u:  # u has a prime factor >= p
            srckeys.append(key(m))
    allk = np.unique(np.concatenate([np.array([k for k in hostkeys if k != float("inf")]), np.array(srckeys)]))
    # thresholds midway between consecutive distinct keys, well inside gaps
    gaps = np.diff(allk)
    cand = np.nonzero(gaps > 2e-3)[0]
    rng = np.random.default_rng(7)
    pick = rng.choice(cand, size=min(nthr, cand.size), replace=False)
    thr = np.sort((allk[pick] + allk[pick + 1]) / 2)
    hk = np.array(hostkeys)
    sk = np.array(srckeys)
    Hb = np.array([(hk > t).sum() for t in thr], dtype=float)
    Sb = np.array([(sk > t).sum() for t in thr], dtype=float)
    g = Group(p, L, delta, c)
    g.set_split(frac_a)
    Se, He = g.curves(A, B, thr)
    return dict(p=p, L=L, frac_a=frac_a, A=A, B=B, c=c, thresholds=len(thr),
                S_maxdiff=float(np.abs(Se - Sb).max()), H_maxdiff=float(np.abs(He - Hb).max()),
                S_range=[float(Sb.min()), float(Sb.max())], H_range=[float(Hb.min()), float(Hb.max())])


def check_cert(delta):
    p, L = 113, 3 * 10 ** 18
    X = L // 1356
    t0 = time.time()
    g = Group(p, L, delta, {})
    g.set_split(0.5)
    S, H = g.size_upset(X)
    Sc, Hc = 214941171975, 214744268486
    return dict(p=p, L="3e18", delta=delta, S=S, H=H, S_cert=Sc, H_cert=Hc,
                S_relerr=(S - Sc) / Sc, H_relerr=(H - Hc) / Hc,
                D=S - H, D_cert=Sc - Hc, D_relerr=((S - H) - (Sc - Hc)) / (Sc - Hc), secs=round(time.time() - t0, 1))


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "phi":
        for p, xm in [(23, 10 ** 9), (113, 10 ** 12), (113, 3 * 10 ** 18), (113, 10 ** 19)]:
            print(json.dumps(check_phi(p, xm)), flush=True)
    elif what == "hist":
        for p, L, d, c in [(23, 10 ** 6, 1e-3, {2: 1, 3: -1, 11: 2}), (47, 10 ** 7, 3e-3, {q: 1 for q in [2, 3, 5, 7]}),
                           (61, 10 ** 8, 1e-2, {q: -1 for q in [41, 43, 47, 53, 59]})]:
            print(json.dumps(check_hist(p, L, d, c)), flush=True)
    elif what == "brute":
        for args in [(23, 3001, 0.5, 1.0, 0.0, {}), (23, 3001, 0.5, 1.0, 0.8, {2: 1, 3: 1, 5: 1}),
                     (23, 4000, 0.5, 0.0, 1.0, {q: 1 for q in [2, 3, 5, 7, 11, 13, 17, 19]}),
                     (23, 4000, 0.4, 1.0, 1.5, {19: 1, 17: 1, 13: -1}),
                     (29, 6001, 0.5, 0.3, 1.0, {2: -1, 23: 1, 19: 1}),
                     (13, 2500, 0.5, 1.0, 2.0, {2: 1, 11: -1})]:
            print(json.dumps(check_brute(*args)), flush=True)
    elif what == "cert":
        for d in [float(v) for v in sys.argv[2].split(",")]:
            print(json.dumps(check_cert(d)), flush=True)
