# Tasks 2.3 (term-by-term claims of Theorem C) and 2.5 (dichotomy of the closing paragraph).
# Everything here concerns the initial segment [1, M] only (no windows).
import sys, time, itertools, random
import numpy as np
from fractions import Fraction
from multiprocessing import Pool
from lib9 import primes_upto, terms, cond_a, cond_b


def summarise(args):
    P, Mmax = args
    P = sorted(P)
    tr = terms(P, Mmax)
    a = cond_a(P); b = cond_b(P)
    z0 = tr['z0']; z2 = tr['z2']; Bs = tr['Bstd']; Bo = tr['Bopt']
    thin = z2 < z0                      # first alternative fails
    thin[0] = False
    fail_std = np.nonzero(thin & (Bs < 0))[0]
    fail_opt = np.nonzero(thin & (Bo < 0))[0]
    neg_std = np.nonzero(Bs < 0)[0]
    lam = float(sum(Fraction(1, p) for p in P))
    out = dict(P=tuple(P) if len(P) <= 16 else (P[0], P[-1], len(P)), lam=lam, a=a, b=b,
               tot_ok=tr['tot_sa_ok'] and tr['tot_sb_ok'] and tr['sum_terms_eq_bound'],
               min_a_G=tr['min_a_G'], min_a_Gp=tr['min_a_Gp'], min_b_G=tr['min_b_G'], min_b_Gp=tr['min_b_Gp'],
               D=tr['D'], first_neg_a=tr['first_neg_a'], first_neg_b=tr['first_neg_b'],
               n_fail_std=len(fail_std), n_fail_opt=len(fail_opt),
               first_fail_std=(int(fail_std[0]), int(Bs[fail_std[0]]), int(z0[fail_std[0]]), int(z2[fail_std[0]])) if len(fail_std) else None,
               first_fail_opt=(int(fail_opt[0]), int(Bo[fail_opt[0]]), int(z0[fail_opt[0]]), int(z2[fail_opt[0]])) if len(fail_opt) else None,
               n_neg_std=len(neg_std), first_neg_std=int(neg_std[0]) if len(neg_std) else None,
               last_thin=int(np.nonzero(thin)[0][-1]) if thin.any() else 0,
               minBopt_thin=int(Bo[thin].min()) if thin.any() else None,
               argminBopt_thin=int(np.nonzero(thin)[0][int(np.argmin(Bo[thin]))]) if thin.any() else None)
    if len(fail_opt):
        j = int(np.argmin(Bo[fail_opt])); M = int(fail_opt[j])
        out['worst_fail_opt'] = (M, int(Bo[M]), int(Bs[M]), int(z0[M]), int(z2[M]), int(tr['T'][M]))
    return out


def report(tag, results):
    st = dict(sets=0, a=0, b=0, neither=0, tot_bad=0, a_neg=0, b_neg=0, a_minG=None, a_minGp=None, b_minG=None, b_minGp=None,
              nota_neg=0, notb_neg=0, fail_std_sets=0, fail_opt_sets=0)
    ex = []
    smallest_nota = None; smallest_notb = None
    for o in results:
        st['sets'] += 1
        if not o['tot_ok']:
            st['tot_bad'] += 1
        if o['a']:
            st['a'] += 1
            if o['first_neg_a'] is not None:
                st['a_neg'] += 1; ex.append(('(a) holds but s_a term negative', o['P'], o['first_neg_a']))
            for k1, k2 in (('a_minG', 'min_a_G'), ('a_minGp', 'min_a_Gp')):
                if o[k2] is not None:
                    st[k1] = o[k2] if st[k1] is None else min(st[k1], o[k2])
        else:
            if o['first_neg_a'] is not None:
                st['nota_neg'] += 1
                rec = (o['first_neg_a'][0], o['P'], o['lam'], o['first_neg_a'])
                if smallest_nota is None or rec[0] < smallest_nota[0]:
                    smallest_nota = rec
        if o['b']:
            st['b'] += 1
            if o['first_neg_b'] is not None:
                st['b_neg'] += 1; ex.append(('(b) holds but s_b term negative', o['P'], o['first_neg_b']))
            for k1, k2 in (('b_minG', 'min_b_G'), ('b_minGp', 'min_b_Gp')):
                if o[k2] is not None:
                    v = Fraction(o[k2], o['D'])
                    st[k1] = v if st[k1] is None else min(st[k1], v)
        else:
            if o['first_neg_b'] is not None:
                st['notb_neg'] += 1
                rec = (o['first_neg_b'][0], o['P'], o['lam'], o['first_neg_b'])
                if smallest_notb is None or rec[0] < smallest_notb[0]:
                    smallest_notb = rec
        if not o['a'] and not o['b']:
            st['neither'] += 1
        if o['n_fail_std']:
            st['fail_std_sets'] += 1
            if len(ex) < 60:
                ex.append(('DICHOTOMY FAILS (standard G)', o['P'], round(o['lam'], 4), 'a' if o['a'] else '', 'b' if o['b'] else '',
                           'first (M,B,z0,z2)=', o['first_fail_std'], 'count', o['n_fail_std']))
        if o['n_fail_opt']:
            st['fail_opt_sets'] += 1
            if len(ex) < 60:
                ex.append(('DICHOTOMY FAILS (best G)', o['P'], round(o['lam'], 4), 'first (M,B,z0,z2)=', o['first_fail_opt'],
                           'count', o['n_fail_opt'], 'worst (M,Bopt,Bstd,z0,z2,T)=', o.get('worst_fail_opt')))
    print('==', tag)
    print('  stats', {k: (str(v) if isinstance(v, Fraction) else v) for k, v in st.items()})
    print('  smallest M with a negative s_a-term among sets violating (a):', smallest_nota)
    print('  smallest M with a negative s_b-term among sets violating (b):', smallest_notb)
    for e in ex[:60]:
        print('   EX', e)
    sys.stdout.flush()


def main():
    mode = sys.argv[1]
    t0 = time.time()
    if mode == 'subsets':
        pmax = int(sys.argv[2]); Mmax = int(sys.argv[3])
        pr = primes_upto(pmax)
        jobs = [(P, Mmax) for r in range(1, len(pr) + 1) for P in itertools.combinations(pr, r)]
        with Pool(6) as pool:
            res = pool.map(summarise, jobs, chunksize=64)
        report('all subsets of primes <= %d, all M <= %d (%d sets)' % (pmax, Mmax, len(jobs)), res)
    elif mode == 'bands':
        Mmax = int(sys.argv[2])
        allp = primes_upto(60000)
        jobs = []
        meta = []
        for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53):
            ps = [p for p in allp if p >= a]
            lam = 0.0
            # choose upper ends where lambda crosses a grid
            grid = [0.6, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.146, 1.17, 1.2, 1.23, 1.27, 1.3, 1.35, 1.4, 1.5]
            gi = 0
            for j, p in enumerate(ps):
                lam += 1.0 / p
                while gi < len(grid) and lam >= grid[gi]:
                    jobs.append((ps[:j + 1], Mmax)); meta.append((a, p, lam))
                    gi += 1
                if gi >= len(grid):
                    break
        with Pool(6) as pool:
            res = pool.map(summarise, jobs, chunksize=1)
        report('bands of consecutive primes [a,b], all M <= %d (%d sets)' % (Mmax, len(jobs)), res)
        for m, o in zip(meta, res):
            print('  band a=%d b=%d lam=%.4f |P|=%s a=%s b=%s last M with z2<z0: %s ; min Bopt over thin M: %s at M=%s ; fails std/opt: %d/%d ; M<=Mmax with Bstd<0: %d (first %s)'
                  % (m[0], m[1], m[2], o['P'][-1] if len(o['P']) == 3 and o['P'][-1] > 16 else len(o['P']), o['a'], o['b'], o['last_thin'], o['minBopt_thin'],
                     o['argminBopt_thin'], o['n_fail_std'], o['n_fail_opt'], o['n_neg_std'], o['first_neg_std']))
    elif mode == 'random':
        Mmax = int(sys.argv[2]); nsets = int(sys.argv[3]); pool_max = int(sys.argv[4])
        rnd = random.Random(708)
        allp = primes_upto(pool_max)
        jobs = []
        for it in range(nsets):
            target = rnd.uniform(0.7, 2.2)
            style = rnd.randint(0, 3)
            if style == 0:
                cand = allp[:]; rnd.shuffle(cand)
            elif style == 1:      # skip a few small primes then dense
                st = rnd.randint(0, 12); cand = allp[st:]
                cand = [p for p in cand if rnd.random() < 0.85]
            elif style == 2:      # two small primes plus a block
                cand = rnd.sample(allp[:8], rnd.randint(1, 3)) + [p for p in allp[rnd.randint(8, 60):] if rnd.random() < 0.9]
            else:                 # random thinning with density favouring small primes
                cand = [p for p in allp if rnd.random() < rnd.choice([0.3, 0.5, 0.7])]
            P = []; lam = 0.0
            for p in cand:
                if lam + 1.0 / p > target:
                    if style == 0:
                        continue
                    break
                P.append(p); lam += 1.0 / p
            if len(P) >= 2:
                jobs.append((sorted(P), Mmax))
        with Pool(6) as pool:
            res = pool.map(summarise, jobs, chunksize=4)
        report('random sets from primes <= %d, all M <= %d (%d sets)' % (pool_max, Mmax, len(jobs)), res)
    print('time %.1f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
