"""Decompose a (H_2) instance found by h2_search.py into the levels (p, j) of the proof of Theorem G.

For each prime p with z_p > 0 and j >= 1 with L = floor(M/p^j) >= 1:
   R_I    = sum_{c in I/p^j} l(w_<p(c) + (j-1) z_p, z_p)         (window side)
   R_init = sum_{u <= L} l(w_<p(u) + (j-1) z_p, z_p)              (initial segment)
   S_int  = the same over u <= L with P+(u) >= p                   (the sources of (M) at (p, L))
   K_pj   = R_init - S_int                                          (the p-smooth u: the allowance)
l(s, z) = (s+z-1)^+ - (s-1)^+.  (M) at (p, L) implies R_I >= S_int, i.e. E_pj := R_init - R_I <= K_pj;
the per-level ratio E_pj/K_pj is the threshold-integrated E/A of the weighted threshold up-sets
{m : w_<p(m) > theta}.  Checks sum R_I = RHS(I) and sum R_init = RHS([1, M]) (Steps 1-2 of Theorem G).

  python h2_levels.py LOGFILE [index]
  python h2_levels.py all      (table over all logs/h2_prod_*.jsonl)
"""
import json
import sys

import numpy as np

import mlib


def ell(s, z):
    return np.maximum(s + z - 1, 0) - np.maximum(s - 1, 0)


def analyse(r):
    M = r['M']
    z = {int(q): float(v) for q, v in r['weights']}
    offs = {int(q): int(a) for q, a in r['offsets']}
    qs = sorted(z)
    E = {q: mlib.Eq(q, M) for q in qs}
    nc = {q: mlib.ncand(q, M) for q in qs}
    pos = np.arange(M, dtype=np.int64)
    # window valuations
    Vw = {}
    for q in qs:
        a = offs[q]
        t = pos - a
        Vw[q] = mlib.vq_of(t, q, E[q]).astype(np.float64)
    # initial segment valuations (k = 1..M)
    k = np.arange(1, M + 1, dtype=np.int64)
    Vk = {}
    for q in qs:
        v = np.zeros(M)
        qk = q
        while qk <= M:
            v[qk - 1::qk] += 1
            qk *= q
        Vk[q] = v
    lpf = np.ones(M + 1, dtype=np.int64)
    for q in range(2, M + 1):
        if lpf[q] == 1:
            lpf[q::q] = q
    wb = sum(z[q] * Vw[q] for q in qs)
    wk = sum(z[q] * Vk[q] for q in qs)
    rhs_I = float(np.maximum(wb - 1, 0).sum())
    rhs_0 = float(np.maximum(wk - 1, 0).sum())
    levels = []
    totR = totR0 = 0.0
    for p in qs:
        zp = z[p]
        wbl = sum(z[q] * Vw[q] for q in qs if q < p) if any(q < p for q in qs) else np.zeros(M)
        j = 1
        while p ** j <= M:
            L = M // p ** j
            sel = Vw[p] >= j
            RI = float(ell(wbl[sel] + (j - 1) * zp, zp).sum())
            u = np.arange(1, L + 1)
            wu = np.zeros(L)
            for q in qs:
                if q < p:
                    wu += z[q] * Vk[q][:L]
            lu = ell(wu + (j - 1) * zp, zp)
            R0 = float(lu.sum())
            # P+(u) >= p  (u = 1 has P+ = 1)
            big = lpf[1:L + 1] >= p
            big[0] = False
            S = float(lu[big].sum())
            K = R0 - S
            levels.append(dict(p=p, j=j, L=L, R_I=RI, R_init=R0, S=S, K=K, E=R0 - RI))
            totR += RI
            totR0 += R0
            j += 1
    return rhs_I, rhs_0, totR, totR0, levels


def main():
    fn = sys.argv[1]
    recs = [json.loads(l) for l in open(fn)]
    idx = int(sys.argv[2]) if len(sys.argv) > 2 else -1
    r = recs[idx]
    rhs_I, rhs_0, totR, totR0, levels = analyse(r)
    print('M=%d family=%s: RHS(I)=%.4f (sum of levels %.4f), RHS([1,M])=%.4f (sum %.4f), LHS=%.4f' % (
        r['M'], r['family'], rhs_I, totR, rhs_0, totR0, r['lhs']))
    Etot = sum(l['E'] for l in levels)
    Ktot = sum(l['K'] for l in levels)
    Stot = sum(l['S'] for l in levels)
    print('  total E_w = %.4f, K = %.4f, E_w/K = %.4f, integrated sources S = %.4f (S/K = %.3f)' % (Etot, Ktot, Etot / max(Ktot, 1e-12), Stot, Stot / max(Ktot, 1e-12)))
    print('  levels with K > 0, sorted by E/K:')
    for l in sorted([l for l in levels if l['K'] > 1e-9], key=lambda l: -l['E'] / l['K'])[:12]:
        print('    p=%3d j=%d L=%5d  E=%.3f K=%.3f E/K=%.3f  S=%.3f (S/K=%.2f)  R_I=%.3f >= S? %s' % (
            l['p'], l['j'], l['L'], l['E'], l['K'], l['E'] / l['K'], l['S'], l['S'] / l['K'], l['R_I'], l['R_I'] >= l['S'] - 1e-9))
    bad = [l for l in levels if l['R_I'] < l['S'] - 1e-9]
    print('  levels with R_I < S (would be a violation of (M) at (p, L)): %d' % len(bad))


if __name__ == '__main__' and sys.argv[1] != 'all':
    main()


def all_logs():
    """for every h2_prod record: E_w/K overall, and the largest per-level E/K among levels whose
    integrated sources S are at least the allowance K (the levels at which (M) has teeth)."""
    import glob
    print('| M | family | obj | LHS | E_w/K (all levels) | S/K (all) | max E/K over levels with S >= K (level) | levels with R_I < S |')
    print('|---|---|---|---|---|---|---|---|')
    for fn in sorted(glob.glob('logs/h2_prod_*.jsonl')):
        for line in open(fn):
            r = json.loads(line)
            rhs_I, rhs_0, totR, totR0, levels = analyse(r)
            Et = sum(l['E'] for l in levels)
            Kt = sum(l['K'] for l in levels)
            St = sum(l['S'] for l in levels)
            nv = [l for l in levels if l['K'] > 1e-9 and l['S'] >= l['K']]
            b = max(nv, key=lambda l: l['E'] / l['K']) if nv else None
            bad = sum(1 for l in levels if l['R_I'] < l['S'] - 1e-9)
            print('| %d | %s | %s | %.1f | %.4f | %.3f | %s | %d |' % (
                r['M'], r['family'], r['objective'], r['lhs'], Et / max(Kt, 1e-12), St / max(Kt, 1e-12),
                ('%.4f (p=%d, j=%d, L=%d, S=%.1f, K=%.1f)' % (b['E'] / b['K'], b['p'], b['j'], b['L'], b['S'], b['K'])) if b else '-', bad), flush=True)


if __name__ == '__main__' and sys.argv[1] == 'all':
    all_logs()
