# Tasks 2.2 / 2.3 / 2.4 (exhaustive part): every window position modulo prod(P).
# For each P (subset of small primes) and each M <= Mmax:
#   * Delta_min(M;P) = min over all windows of Delta(I;P)      (true value)
#   * Lemma 9.7 as a pointwise identity and as an identity of constants
#   * per pair: min over windows of c(q,p) versus max(-z1, 2 z0 - L - n_q)
#   * bound of Prop 9.10 (standard split and best split) versus Delta_min
import sys, time, itertools
import numpy as np
from math import prod
from multiprocessing import Pool
from lib9 import primes_upto, omega_arr, pc, terms, cond_a, cond_b


def analyse(args):
    P, Mmax = args
    P = sorted(P)
    N = prod(P)
    n = N + Mmax
    w = omega_arr(P, n, dtype=np.int8)
    f = np.maximum(w - 1, 0).astype(np.int8)
    cf = np.zeros(n + 1, dtype=np.int32)
    cf[1:] = np.cumsum(f[1:], dtype=np.int32)
    T = np.zeros(Mmax + 1, dtype=np.int64)
    T[1:] = np.cumsum(np.maximum(w[1:Mmax + 1].astype(np.int64) - 2, 0))
    out = dict(P=tuple(P), N=N, Mmax=Mmax)
    # true Delta_min for each M
    dmin = np.zeros(Mmax + 1, dtype=np.int64)
    smin = np.zeros(Mmax + 1, dtype=np.int64)
    for M in range(1, Mmax + 1):
        win = cf[M:N + M] - cf[0:N]
        smin[M] = int(win.min())
        dmin[M] = smin[M] - T[M]
    out['dmin'] = dmin
    out['smin'] = smin
    out['T'] = T
    # pairs
    Hsum = np.zeros(n + 1, dtype=np.int8)
    sumz1 = np.zeros(Mmax + 1, dtype=np.int64)
    pair_viol = []      # violations of the per-pair lower bound
    Bstd = np.zeros(Mmax + 1, dtype=np.int64)
    Bopt = np.zeros(Mmax + 1, dtype=np.int64)
    tight = 0
    npairchecks = 0
    for i, q in enumerate(P):
        Q = P[:i]
        for p in P[i + 1:]:
            d = q * p
            K = n // d
            cof = np.arange(1, K + 1, dtype=np.int64)
            ind = np.ones(K, dtype=bool)
            for r in Q:
                ind &= (cof % r != 0)
            h = np.zeros(n + 1, dtype=np.int8)
            h[d * cof] = ind
            Hsum += h
            ch = np.zeros(n + 1, dtype=np.int32)
            ch[1:] = np.cumsum(h[1:], dtype=np.int32)
            Lmax = Mmax // d
            wq = omega_arr(Q, Lmax)
            c0 = pc(wq == 0)
            c1 = pc(wq == 1)
            for M in range(1, Mmax + 1):
                L = M // d
                z0 = int(c0[L]); z1 = int(c1[L])
                sumz1[M] += z1
                cmin = int((ch[M:N + M] - ch[0:N]).min()) - z1
                npairchecks += 1
                if L >= 1:
                    lb = max(-z1, 2 * z0 - L - i)
                    Bopt[M] += lb
                    Bstd[M] += (2 * z0 - L - i) if L >= q else -z1
                else:
                    lb = 0
                if cmin < lb:
                    pair_viol.append((tuple(P), M, q, p, cmin, lb))
                if cmin == lb:
                    tight += 1
            del h, ch
    out['l97_point'] = bool(np.array_equal(f[1:], Hsum[1:]))
    out['l97_const'] = bool(np.array_equal(T, sumz1))
    out['pair_viol'] = pair_viol
    out['npairchecks'] = npairchecks
    out['pair_tight'] = tight
    out['Bstd'] = Bstd
    out['Bopt'] = Bopt
    # cross-check Bstd/Bopt against the independent routine in lib9.terms
    tr = terms(P, Mmax)
    out['B_cross'] = bool(np.array_equal(tr['Bstd'], Bstd) and np.array_equal(tr['Bopt'], Bopt))
    out['tr'] = {k: tr[k] for k in ('tot_sa_ok', 'tot_sb_ok', 'sum_terms_eq_bound', 'min_a_G', 'min_a_Gp',
                                     'min_b_G', 'min_b_Gp', 'first_neg_a', 'first_neg_b', 'D')}
    out['a'] = cond_a(P) if P else True
    out['b'] = cond_b(P) if P else True
    return out


def main():
    pmax = int(sys.argv[1]); Mmax = int(sys.argv[2])
    must = int(sys.argv[3]) if len(sys.argv) > 3 else 0   # only subsets containing this prime
    Nmax = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 12
    pr = primes_upto(pmax)
    jobs = []
    for r in range(1, len(pr) + 1):
        for P in itertools.combinations(pr, r):
            if must and must not in P:
                continue
            if prod(P) > Nmax:
                continue
            jobs.append((P, Mmax))
    jobs.sort(key=lambda a: -prod(a[0]))
    t0 = time.time()
    tot = dict(sets=0, PM=0, windows=0, dneg=0, dzero=0, bound_gt=0, bopt_gt=0, pairchecks=0, pairviol=0,
               l97bad=0, cross_bad=0, a_sets=0, b_sets=0, a_term_neg=0, b_term_neg=0, stot_bad=0, pair_tight=0)
    worst = None      # smallest Delta_min
    worst_rel = None
    examples = []
    with Pool(6) as pool:
        for o in pool.imap_unordered(analyse, jobs, chunksize=1):
            tot['sets'] += 1
            Mm = o['Mmax']
            tot['PM'] += Mm
            tot['windows'] += Mm * o['N']
            d = o['dmin'][1:]
            tot['dneg'] += int((d < 0).sum())
            tot['dzero'] += int((d == 0).sum())
            tot['bound_gt'] += int((o['Bstd'][1:] > d).sum())
            tot['bopt_gt'] += int((o['Bopt'][1:] > d).sum())
            tot['pairchecks'] += o['npairchecks']
            tot['pairviol'] += len(o['pair_viol'])
            tot['pair_tight'] += o['pair_tight']
            if not (o['l97_point'] and o['l97_const']):
                tot['l97bad'] += 1
            if not o['B_cross']:
                tot['cross_bad'] += 1
            tr = o['tr']
            if not (tr['tot_sa_ok'] and tr['tot_sb_ok'] and tr['sum_terms_eq_bound']):
                tot['stot_bad'] += 1
            if o['a']:
                tot['a_sets'] += 1
                if tr['first_neg_a'] is not None:
                    tot['a_term_neg'] += 1
                    examples.append(('a-term-neg', o['P'], tr['first_neg_a']))
            if o['b']:
                tot['b_sets'] += 1
                if tr['first_neg_b'] is not None:
                    tot['b_term_neg'] += 1
                    examples.append(('b-term-neg', o['P'], tr['first_neg_b']))
            if (d < 0).any():
                M = int(np.nonzero(d < 0)[0][0]) + 1
                examples.append(('DELTA NEGATIVE', o['P'], M, int(d[M - 1])))
            if o['pair_viol']:
                examples.append(('pair-viol', o['pair_viol'][:3]))
            if (o['Bopt'][1:] > d).any():
                M = int(np.nonzero(o['Bopt'][1:] > d)[0][0]) + 1
                examples.append(('BOUND>DELTA', o['P'], M, int(o['Bopt'][M]), int(d[M - 1])))
            # smallest Delta relative to window sum, among cases with T>0
            Tm = o['T'][1:]; sm = o['smin'][1:]
            mask = Tm > 0
            if mask.any():
                rel = (d[mask] / sm[mask].astype(float))
                j = int(np.argmin(rel))
                Ms = np.nonzero(mask)[0] + 1
                rec = (float(rel[j]), o['P'], int(Ms[j]), int(d[mask][j]), int(sm[mask][j]), int(Tm[mask][j]))
                if worst_rel is None or rec[0] < worst_rel[0]:
                    worst_rel = rec
    print('args', sys.argv[1:])
    print('totals', tot)
    print('smallest Delta_min/(window sum) among (P,M) with T(M)>0: (ratio, P, M, Delta_min, min window sum, T)', worst_rel)
    for e in examples[:40]:
        print('  EX', e)
    print('time %.1f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
