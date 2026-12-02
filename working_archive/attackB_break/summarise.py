"""Tables for NOTES.md from the logs.

  python summarise.py hs      : (HS) production, worst E/A per (p, L) in three bands of t = L/X
  python summarise.py mc      : general up-sets (min cut)
  python summarise.py h2      : hinge inequality
  python summarise.py verify  : exact (M) checks of all windows
"""
import glob
import json
import sys
from collections import defaultdict


def hs():
    rows = []
    for fn in glob.glob('logs/hs_prod_*.jsonl') + glob.glob('logs/hs_big_*.jsonl'):
        for line in open(fn):
            r = json.loads(line)
            rows.append(r)
    by = defaultdict(list)
    for r in rows:
        by[(r['p'], r['L'])].append(r)
    print('| p | L | worst E/A, t <= 2p (S small) | worst E/A, t > 2p and S < A | worst E/A, S >= A (sources >= allowance) | min D (any X) | centred at the S>=A point |')
    print('|---|---|---|---|---|---|---|')
    for (p, L) in sorted(by):
        rs = by[(p, L)]
        low = [r for r in rs if r['t'] <= 2 * p]
        mid = [r for r in rs if r['t'] > 2 * p and r['target']['S'] < r['target']['A']]
        nv = [r for r in rs if r['target']['S'] >= r['target']['A']]
        f = lambda r: '%.3f (t=%g, S=%d, A=%d, D=%d)' % (r['target']['EA'], r['t'], r['target']['S'], r['target']['A'], r['target']['D'])
        a = max(low, key=lambda r: r['target']['EA']) if low else None
        m = max(mid, key=lambda r: r['target']['EA']) if mid else None
        b = max(nv, key=lambda r: r['target']['EA']) if nv else None
        dmin = min(r['full']['all']['Dmin'] for r in rs)
        print('| %d | %d | %s | %s | %s | %d | %s |' % (p, L, f(a) if a else '-', f(m) if m else '-', f(b) if b else '-', dmin,
                                                   ('%.3f' % b['rho_centred_target']) if b else '-'))


def mc():
    print('| p | L | rho_low found | S, H, A_low of worst up-set | first generators | deficit | analyses |')
    print('|---|---|---|---|---|---|---|')
    recs = []
    for fn in glob.glob('logs/mc_prod_*.jsonl') + glob.glob('logs/mc_proved_*.jsonl'):
        for line in open(fn):
            recs.append(json.loads(line))
    for r in sorted(recs, key=lambda r: (r['p'], r['L'])):
        c = r['U_counts'] or {}
        print('| %d | %d | %.4f | S=%s H=%s A_low=%s | %s | %s | %d |' % (r['p'], r['L'], r['rho'], c.get('S'), c.get('H'), c.get('A_low'),
                                                                   r['U_gens'][:6], r['deficit'], r['n_mincut_analyses']))


def theorem_g_budget(M, weights):
    """K = sum_{2<=k<=M} min(z_{P+(k)}, (w(k)-1)^+): under (M) the proof of Theorem G gives E_w <= K."""
    import numpy as np
    z = dict((int(q), float(v)) for q, v in weights)
    lpf = np.ones(M + 1, dtype=np.int64)
    w = np.zeros(M + 1)
    for q in range(2, M + 1):
        if lpf[q] == 1:
            lpf[q::q] = q
            zq = z.get(q, 0.0)
            if zq:
                qk = q
                while qk <= M:
                    w[qk::qk] += zq
                    qk *= q
    zl = np.array([z.get(int(q), 0.0) for q in lpf])
    K = np.minimum(zl, np.maximum(w - 1, 0))[2:].sum()
    return float(K)


def h2():
    recs = []
    for fn in glob.glob('logs/h2_prod_*.jsonl'):
        for line in open(fn):
            recs.append(json.loads(line))
    print('| M | family | objective | LHS | RHS(I) | GAIN = RHS([1,M]) - LHS | E_w/GAIN | E_w/K | LHS/RHS | support (w=1 / fractional) |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for r in sorted(recs, key=lambda r: (r['M'], r['family'], r['objective'])):
        ew = r['rhs_init'] - r['rhs']
        K = theorem_g_budget(r['M'], r['weights'])
        nfrac = sum(1 for q, v in r['weights'] if 0.001 < v < 0.999)
        print('| %d | %s | %s | %.1f | %.1f | %.1f | %.4f | %.4f | %.4f | %d (%d / %d) |' % (
            r['M'], r['family'], r['objective'], r['lhs'], r['rhs'], r['gain'], ew / r['gain'] if r['gain'] > 0 else float('nan'),
            ew / K if K > 0 else float('nan'), r['lhs'] / max(r['rhs'], 1e-9), r['support_size'], r['n_weight_one'], nfrac))


def verify():
    n = 0
    bad = 0
    nd = 0
    worst = None
    for fn in glob.glob('logs/verify_*.jsonl'):
        for line in open(fn):
            r = json.loads(line)
            n += 1
            if r['deficit'] != '0':
                bad += 1
            if 'direct' in r:
                nd += 1
                if r['direct']['sources'] != r['direct']['matched']:
                    bad += 1
            if worst is None or r['rho_low'] > worst['rho_low']:
                worst = r
    print('windows checked exactly: %d (direct individual matchings: %d); failures: %d' % (n, nd, bad))
    print('largest rho_low among them:', json.dumps(worst))


if __name__ == '__main__':
    {'hs': hs, 'mc': mc, 'h2': h2, 'verify': verify}[sys.argv[1]]()
