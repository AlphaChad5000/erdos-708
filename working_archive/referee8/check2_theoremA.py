# Referee check 2: Lemmas 9.3, 9.4, 9.5 and Theorem A, exhaustively for small parameters and
# on adversarial windows for larger ones.  NumPy, written from scratch.
#   part A1: every thin P (sum 1/p <= 1/2) inside primes <= 23 with prod(P) <= QCAP, EVERY M <= MMAX,
#            EVERY window position x mod prod(P): sigma>=tau for all pairs, Lemma 9.4 (i),(ii),
#            omega-form of (H_2[P]), omega-chain of Lemma 9.5 for every anchor.  Raw definitions.
#   part A2: every thin P inside primes <= 23 (largest product 7436429), every pair, every x modulo the
#            relevant modulus q*p*prod(r<q), M = L*q*p and M = L*q*p + q*p - 1 for L <= LMAX.
#   part B : non-thin P inside primes <= 23: where does sigma >= tau first fail (cofactor form), with
#            raw confirmation of the failing windows.
#   part C : adversarial windows (given by residues) for larger thin sets and larger M.
import numpy as np, sys, time, itertools, random
from fractions import Fraction
from math import prod
from multiprocessing import Pool

PR = [2, 3, 5, 7, 11, 13, 17, 19, 23]
HALF = Fraction(1, 2)

def lam(P): return sum(Fraction(1, p) for p in P)

def subsets(pr, kmin=2):
    for k in range(kmin, len(pr) + 1):
        for c in itertools.combinations(pr, k):
            yield list(c)

# ---------------------------------------------------------------- part A1
def a1_one(args):
    P, MMAX = args
    Q = prod(P); n = Q + MMAX
    om = np.zeros(n + 1, dtype=np.int16); lp = np.zeros(n + 1, dtype=np.int16)
    for p in sorted(P, reverse=True):
        om[p::p] += 1; lp[p::p] = p
    om[0] = 0; lp[0] = 0
    cs1 = np.cumsum(np.maximum(om - 1, 0), dtype=np.int64)          # cs1[i] = sum_{1<=y<=i} (omega(y)-1)^+
    cs2 = np.cumsum(np.maximum(om[:MMAX + 1] - 2, 0), dtype=np.int64)
    yy = np.arange(n + 1)
    pairs = []
    for i, q in enumerate(P):
        for p in P[i + 1:]:
            ind = (lp == q) & (yy % p == 0)
            mid = [r for r in P if q < r < p]
            anymid = np.zeros(MMAX + 1, dtype=bool)
            for r in mid: anymid[r::r] = True
            anymid[0] = False
            css = np.cumsum(ind, dtype=np.int64)
            cst = np.cumsum(ind[:MMAX + 1] & anymid, dtype=np.int64)
            pairs.append((q, p, css, cst, [r for r in P if r < q], mid))
    res = dict(P=P, checks=0, pair_checks=0, min_Dom=None, argM=None, min_pair_slack_when_tau_pos=None,
               tau_pos=0, viol=[], min_star_slack=None)
    for M in range(1, MMAX + 1):
        mn = int((cs1[M:M + Q] - cs1[:Q]).min())
        D = mn - int(cs2[M])
        res['checks'] += 1
        if D < 0: res['viol'].append(('Domega<0', M, D))
        if res['min_Dom'] is None or D < res['min_Dom']: res['min_Dom'] = D; res['argM'] = M
        for a in P:
            star = sum(M // (a * p) for p in P if p != a)
            if mn < star: res['viol'].append(('L9.5 chain', M, a, mn, star))
            sl = mn - star
            if res['min_star_slack'] is None or sl < res['min_star_slack']: res['min_star_slack'] = sl
        for q, p, css, cst, below, mid in pairs:
            s = int((css[M:M + Q] - css[:Q]).min()); t = int(cst[M]); L = M // (q * p)
            res['pair_checks'] += 1
            if s < t: res['viol'].append(('sigma<tau', M, q, p, s, t))
            if s < L - sum(L // r + 1 for r in below): res['viol'].append(('9.4(i)', M, q, p, s))
            if t > sum(L // r for r in mid): res['viol'].append(('9.4(ii)', M, q, p, t))
            if t > 0:
                res['tau_pos'] += 1
                if res['min_pair_slack_when_tau_pos'] is None or s - t < res['min_pair_slack_when_tau_pos']:
                    res['min_pair_slack_when_tau_pos'] = s - t
    return res

def partA1(QCAP, MMAX, nproc):
    sets = [P for P in subsets(PR) if lam(P) <= HALF and prod(P) <= QCAP]
    sets.sort(key=prod, reverse=True)
    t0 = time.time()
    print("part A1: %d thin sets with product <= %d, all M <= %d, all x mod prod(P)" % (len(sets), QCAP, MMAX))
    tot = dict(checks=0, pair_checks=0, tau_pos=0, windows=0)
    nv = 0; gmin = None; gpair = None
    with Pool(nproc) as pool:
        for r in pool.imap_unordered(a1_one, [(P, MMAX) for P in sets]):
            tot['checks'] += r['checks']; tot['pair_checks'] += r['pair_checks']; tot['tau_pos'] += r['tau_pos']
            tot['windows'] += r['checks'] * prod(r['P'])
            if r['viol']:
                nv += len(r['viol']); print("VIOLATION", r['P'], r['viol'][:5])
            if len(r['P']) >= 3:
                print("  P=%s prod=%d lam=%.4f  min_x,M D_omega=%s (M=%s)  min(sigma-tau | tau>0)=%s  #(pair,M) with tau>0: %d  min star slack=%s"
                      % (r['P'], prod(r['P']), float(lam(r['P'])), r['min_Dom'], r['argM'], r['min_pair_slack_when_tau_pos'], r['tau_pos'], r['min_star_slack']))
            if r['min_pair_slack_when_tau_pos'] is not None and (gpair is None or r['min_pair_slack_when_tau_pos'] < gpair):
                gpair = r['min_pair_slack_when_tau_pos']
    print("part A1 totals: (P,M) checked %d; (P,M,pair) checked %d of which tau>0: %d; windows (P,M,x mod prod P) covered %d; violations %d; min sigma-tau when tau>0: %s; %.1fs"
          % (tot['checks'], tot['pair_checks'], tot['tau_pos'], tot['windows'], nv, gpair, time.time() - t0))

# ---------------------------------------------------------------- part A2
def a2_one(args):
    P, LMAX = args
    out = dict(P=P, pair_checks=0, tau_pos=0, viol=[], min_slack_tau_pos=None, windows=0)
    for i, q in enumerate(P):
        for p in P[i + 1:]:
            below = [r for r in P if r < q]; mid = [r for r in P if q < r < p]
            qp = q * p; Qp = qp * prod(below)
            Mtop = LMAX * qp + qp - 1
            n = Qp + Mtop
            ind = np.zeros(n + 1, dtype=np.int8)
            ind[qp::qp] = 1
            for r in below: ind[r::r] = 0
            ind[0] = 0
            cs = np.cumsum(ind, dtype=np.int32)
            # tau as a function of L, from the definition on k = 1..Mtop
            kk = np.zeros(Mtop + 1, dtype=bool)
            for r in mid: kk[r::r] = True
            tk = (ind[:Mtop + 1] == 1) & kk
            cst = np.cumsum(tk, dtype=np.int64)
            for L in range(0, LMAX + 1):
                for M in (L * qp, L * qp + qp - 1):
                    if M < 1: continue
                    s = int((cs[M:M + Qp] - cs[:Qp]).min()); t = int(cst[M])
                    out['pair_checks'] += 1; out['windows'] += Qp
                    if s < t: out['viol'].append(('sigma<tau', q, p, M, s, t))
                    if s < L - sum(L // r + 1 for r in below): out['viol'].append(('9.4(i)', q, p, M, s))
                    if t > sum(L // r for r in mid): out['viol'].append(('9.4(ii)', q, p, M, t))
                    if t > 0:
                        out['tau_pos'] += 1
                        if out['min_slack_tau_pos'] is None or s - t < out['min_slack_tau_pos']:
                            out['min_slack_tau_pos'] = s - t
    return out

def partA2(LMAX, nproc):
    sets = [P for P in subsets(PR) if lam(P) <= HALF]
    sets.sort(key=prod, reverse=True)
    t0 = time.time()
    print("part A2: %d thin sets inside primes<=23 (max product %d), M = L*qp and L*qp+qp-1, L<=%d" % (len(sets), max(prod(P) for P in sets), LMAX))
    pc = tp = nv = w = 0; g = None
    with Pool(nproc) as pool:
        for r in pool.imap_unordered(a2_one, [(P, LMAX) for P in sets]):
            pc += r['pair_checks']; tp += r['tau_pos']; nv += len(r['viol']); w += r['windows']
            if r['viol']: print("VIOLATION", r['P'], r['viol'][:5])
            if r['min_slack_tau_pos'] is not None and (g is None or r['min_slack_tau_pos'] < g): g = r['min_slack_tau_pos']
            if len(r['P']) >= 5: print("  P=%s lam=%.4f pair checks %d tau>0 in %d, min(sigma-tau|tau>0)=%s" % (r['P'], float(lam(r['P'])), r['pair_checks'], r['tau_pos'], r['min_slack_tau_pos']))
    print("part A2 totals: (P,pair,M) %d, with tau>0: %d, window classes covered %d, violations %d, min(sigma-tau | tau>0) = %s; %.1fs" % (pc, tp, w, nv, g, time.time() - t0))

# ---------------------------------------------------------------- part B
def run_min(R, LMAX):
    """m[L] = min over runs of L consecutive positive integers of #integers with no prime factor in R."""
    Q = prod(R) if R else 1
    n = Q + LMAX
    free = np.ones(n + 1, dtype=np.int8); free[0] = 0
    for r in R: free[r::r] = 0
    cs = np.cumsum(free, dtype=np.int32)
    m = [0] * (LMAX + 1); arg = [0] * (LMAX + 1)
    for L in range(1, LMAX + 1):
        d = cs[L:L + Q] - cs[:Q]
        a = int(d.argmin()); m[L] = int(d[a]); arg[L] = a
    return m, arg

def raw_sigma_tau(P, M, x, q, p):
    s = 0
    for b in range(x + 1, x + M + 1):
        if b % q == 0 and b % p == 0 and all(b % r for r in P if r < q): s += 1
    t = 0
    for k in range(q * p, M + 1, q * p):
        if all(k % r for r in P if r < q) and any(k % r == 0 for r in P if q < r < p): t += 1
    return s, t

def raw_D(P, M, x):
    def Om(n):
        c = 0
        for p in P:
            while n % p == 0: n //= p; c += 1
        return c
    return sum(max(Om(b) - 1, 0) for b in range(x + 1, x + M + 1)) - sum(max(Om(k) - 2, 0) for k in range(1, M + 1))

def partB(LMAX):
    t0 = time.time()
    cache = {}
    for R in [[]] + [list(c) for k in range(1, 9) for c in itertools.combinations(PR[:8], k)]:
        cache[tuple(R)] = run_min(R, LMAX)
    print("part B: run minima for %d sets R inside primes<=19, L<=%d: %.1fs" % (len(cache), LMAX, time.time() - t0))
    nsets = 0; nfail_sets = 0; npairs = 0; nfail_pairs = 0
    best_lam = None; best_remark = None; smallestM = None
    thin_fail = 0; remark_fail = 0
    fails = []
    for P in subsets(PR, 3):
        nsets += 1
        l = lam(P); failed = False
        for i, q in enumerate(P):
            for p in P[i + 1:]:
                mid = [r for r in P if q < r < p]
                if not mid: continue
                below = [r for r in P if r < q]
                m, arg = cache[tuple(below)]
                npairs += 1
                u = np.arange(LMAX + 1)
                fr = np.ones(LMAX + 1, dtype=bool); fr[0] = False
                for r in below: fr[r::r] = False
                hm = np.zeros(LMAX + 1, dtype=bool)
                for r in mid: hm[r::r] = True
                ts = np.cumsum(fr & hm)
                rem = sum(Fraction(1, r) for r in P if r < p and r != q)
                for L in range(1, LMAX + 1):
                    if m[L] < ts[L]:
                        failed = True; nfail_pairs += 1
                        M = L * q * p
                        fails.append((float(l), P, q, p, L, M, m[L], int(ts[L]), arg[L], float(rem)))
                        if l <= HALF: thin_fail += 1
                        if rem <= HALF: remark_fail += 1
                        if best_lam is None or l < best_lam[0]: best_lam = (l, P, q, p, L, M, m[L], int(ts[L]))
                        if best_remark is None or rem < best_remark[0]: best_remark = (rem, P, q, p, L, M)
                        if smallestM is None or M < smallestM[0]: smallestM = (M, P, q, p, L, m[L], int(ts[L]))
                        break
        if failed: nfail_sets += 1
    print("part B: sets with >=3 primes inside primes<=23: %d; pairs with a prime between: %d" % (nsets, npairs))
    print("  sets with some pair sigma<tau possible (L<=%d): %d ; failing pairs: %d" % (LMAX, nfail_sets, nfail_pairs))
    print("  failing pairs in THIN sets: %d ; failing pairs satisfying the remark's weaker condition: %d" % (thin_fail, remark_fail))
    if best_lam:
        print("  smallest sum 1/p among failing sets: %.5f = %s  P=%s pair (q,p)=(%d,%d) L=%d M=%d min sigma=%d tau=%d" % (float(best_lam[0]), best_lam[0], best_lam[1], best_lam[2], best_lam[3], best_lam[4], best_lam[5], best_lam[6], best_lam[7]))
        print("  smallest remark-sum (r in P, r<p, r!=q) among failing pairs: %.5f  P=%s pair=(%d,%d) L=%d M=%d" % (float(best_remark[0]), best_remark[1], best_remark[2], best_remark[3], best_remark[4], best_remark[5]))
        print("  smallest M with a failing pair: M=%d P=%s pair=(%d,%d) L=%d min sigma=%d tau=%d" % smallestM)
        # raw confirmation on the actual window for a few failures (smallest M ones and smallest lam ones)
        fails.sort(key=lambda f: f[5])
        chosen = fails[:6] + sorted(fails)[:6]
        for (l, P, q, p, L, M, mL, tL, a, rem) in chosen:
            x = q * p * a                     # multiples of qp in (x, x+M] are qp*(a+1..a+L)
            if M > 400000: continue
            s, t = raw_sigma_tau(P, M, x, q, p)
            D = raw_D(P, M, x)
            print("   raw check P=%s lam=%.4f (q,p)=(%d,%d) M=%d x=%d: sigma=%d tau=%d (predicted %d,%d)  D_Omega(window)=%d" % (P, l, q, p, M, x, s, t, mL, tL, D))
            assert (s, t) == (mL, tL)
    print("part B done %.1fs" % (time.time() - t0))

# ---------------------------------------------------------------- part C
def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return [int(i) for i in np.nonzero(s)[0]]

def eval_window(P, M, res, tau_cache):
    """window given by residues res[p] = x mod p.  Returns (#pair violations, min(sigma-tau), D_omega, min star slack, 9.4(i) violations)."""
    i = np.arange(1, M + 1, dtype=np.int64)
    om = np.zeros(M, dtype=np.int16); lp = np.zeros(M, dtype=np.int32)
    div = {}
    for p in sorted(P, reverse=True):
        d = ((res[p] + i) % p == 0); div[p] = d
        om += d; lp[d] = p
    tot = int(np.maximum(om - 1, 0).sum())
    key = (tuple(P), M)
    if key not in tau_cache:
        om0 = np.zeros(M + 1, dtype=np.int16); lp0 = np.zeros(M + 1, dtype=np.int32)
        for p in sorted(P, reverse=True):
            om0[p::p] += 1; lp0[p::p] = p
        om0[0] = 0; lp0[0] = 0
        taus = {}
        for a, q in enumerate(P):
            isq = (lp0 == q)
            for p in P[a + 1:]:
                mid = [r for r in P if q < r < p]
                if not mid: taus[(q, p)] = 0; continue
                hm = np.zeros(M + 1, dtype=bool)
                for r in mid: hm[r::r] = True
                e = isq.copy(); e &= hm; e[np.arange(M + 1) % p != 0] = False
                taus[(q, p)] = int(e.sum())
        tau_cache[key] = (taus, int(np.maximum(om0 - 2, 0).sum()))
    taus, lhs = tau_cache[key]
    nviol = 0; mins = None; v94 = 0; ssum = 0
    for a, q in enumerate(P):
        isq = (lp == q)
        below = [r for r in P if r < q]
        for p in P[a + 1:]:
            s = int((isq & div[p]).sum()); t = taus[(q, p)]; ssum += s
            L = M // (q * p)
            if s < L - sum(L // r + 1 for r in below): v94 += 1
            if s < t: nviol += 1
            if t > 0 and (mins is None or s - t < mins): mins = s - t
    assert ssum == tot                                  # Lemma 9.3, sigma side
    assert sum(taus.values()) == lhs                    # Lemma 9.3, tau side
    star = min(tot - sum(M // (a * p) for p in P if p != a) for a in P)
    return nviol, mins, tot - lhs, star, v94

def partC(tlimit):
    rng = random.Random(99); nrng = np.random.default_rng(99)
    allp = primes_upto(200)
    t0 = time.time(); cache = {}
    stats = dict(windows=0, pair_viol=0, v94=0, Dneg=0, starneg=0, min_pair=None, minD=None, tau_pos_windows=0)
    families = [[7, 11, 13, 17, 19, 23], [5, 7, 11, 17], [5, 7, 17, 19, 23], [3, 17, 19, 23], [5, 11, 13, 17, 19],
                [11, 13, 17, 19, 23, 29, 31, 37, 41, 43], [3, 11, 17], [5, 7, 11, 23],
                [p for p in allp if 47 <= p <= 199], [13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59]]
    for P in families: assert lam(P) <= HALF, P
    while time.time() - t0 < tlimit:
        if rng.random() < 0.5:
            P = rng.choice(families)
        else:  # random maximal thin set from primes <= 97
            pool = [p for p in allp if p <= 97 and p >= rng.choice([3, 5, 7, 11])]
            rng.shuffle(pool); P = []
            for p in pool:
                if lam(P + [p]) <= HALF: P.append(p)
            P.sort()
        if len(P) < 3: continue
        if len(P) > 14: P = sorted(rng.sample(P, 14)) if rng.random() < 0.5 else P[:14]
        # target pair with a prime between
        a = rng.randrange(0, len(P) - 2); c = rng.randrange(a + 2, len(P))
        q, p = P[a], P[c]; mid = [r for r in P if q < r < p]
        L = rng.choice([mid[0], mid[0] + 1, mid[-1], 2 * mid[0], rng.randint(mid[0], 4 * mid[-1]), rng.randint(1, 3000)])
        M = L * q * p + rng.choice([0, 0, q * p - 1, rng.randint(0, q * p - 1)])
        if M > 3_000_000 or M < 1: continue
        cache.clear()
        for mode in ('zero', 'centre', 'anticoincide', 'cover_cofactors', 'cover_cofactors', 'random', 'cover_then_anti'):
            res = {}
            if mode == 'zero':
                for r in P: res[r] = 0
            elif mode == 'centre':
                for r in P: res[r] = (-(M // 2)) % r
            elif mode == 'random':
                for r in P: res[r] = rng.randrange(r)
            if mode in ('anticoincide',):
                cov = np.zeros(M + 1, dtype=bool)
                for r in sorted(P, reverse=rng.random() < 0.5):
                    # residue class of positions i (mod r) hit by multiples of r: i = -res mod r ; choose least covered class
                    cnt = np.bincount(np.nonzero(cov[1:])[0] % r + 0, minlength=r)[:r]   # index (i-1) mod r
                    # number of positions in class as well: prefer classes with fewer elements then fewer overlaps
                    k = int(np.argmin(cnt + nrng.random(r) * 0.5))
                    # positions i with (i-1) % r == k  -> need res + i == 0 mod r for i = k+1  -> res = -(k+1)
                    res[r] = (-(k + 1)) % r
                    cov[k + 1::r] = True
            if mode in ('cover_cofactors', 'cover_then_anti'):
                res[q] = 0; res[p] = 0
                Lr = M // (q * p)
                unc = np.ones(Lr + 1, dtype=bool); unc[0] = False     # cofactors t=1..Lr of the multiples x + qp*t
                for r in sorted([r for r in P if r < q], key=lambda r_: rng.random() if mode == 'cover_cofactors' and rng.random() < 0.3 else r_):
                    cnt = np.bincount(np.nonzero(unc)[0] % r, minlength=r)
                    cr = int(np.argmax(cnt + nrng.random(r) * 0.5))
                    unc[cr::r] = False if cr else unc[cr::r]
                    if cr == 0: unc[r::r] = False
                    else: unc[cr::r] = False
                    res[r] = (-(q * p) * cr) % r                 # r | x + qp*t  for t = cr mod r
                for r in P:
                    if r not in res:
                        res[r] = rng.randrange(r) if mode == 'cover_cofactors' else (-(M // 2)) % r
            nviol, mins, D, star, v94 = eval_window(P, M, res, cache)
            stats['windows'] += 1
            stats['pair_viol'] += nviol; stats['v94'] += v94
            if nviol: print("PAIR VIOLATION in thin set", P, M, mode, res)
            if D < 0: stats['Dneg'] += 1; print("D_omega<0", P, M, mode, res)
            if star < 0: stats['starneg'] += 1; print("star chain violated", P, M, mode, res)
            if mins is not None:
                stats['tau_pos_windows'] += 1
                if stats['min_pair'] is None or mins < stats['min_pair'][0]: stats['min_pair'] = (mins, P, M, mode, (q, p))
            if stats['minD'] is None or D < stats['minD'][0]: stats['minD'] = (D, P, M, mode)
    print("part C: %.1fs" % (time.time() - t0))
    for k, v in stats.items(): print("  %-18s %s" % (k, v))

if __name__ == "__main__":
    part = sys.argv[1]
    if part == 'A1': partA1(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    elif part == 'A2': partA2(int(sys.argv[2]), int(sys.argv[3]))
    elif part == 'B': partB(int(sys.argv[2]))
    elif part == 'C': partC(float(sys.argv[2]))
