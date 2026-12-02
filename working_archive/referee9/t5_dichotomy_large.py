# Task 2.5 at large M: bands of consecutive primes, M sampled on a grid up to Mmax.
# For each sampled M: z0(M;P), z2(M;P), and the bound of Prop 9.10 with G = {L>=q} (Bstd)
# and with the best split (Bopt).  Low-memory: tables indexed by cofactor size only.
import sys, time, random
import numpy as np
from multiprocessing import Pool
from lib9 import primes_upto, omega_arr, pc, terms, cond_a, cond_b


def run(args):
    a, b, Mmax, nsamp, seed = args
    allp = primes_upto(b)
    P = [p for p in allp if p >= a]
    Parr = np.array(P, dtype=np.int64)
    lam = float(np.sum(1.0 / Parr))
    # sample points
    rnd = random.Random(seed)
    Ms = set(int(round(10 ** (3 + (np.log10(Mmax) - 3) * j / (nsamp - 1)))) for j in range(nsamp))
    Ms |= set(rnd.randint(1000, Mmax) for _ in range(nsamp // 4))
    Ms = sorted(Ms)
    # z0, z2 at the sample points (chunked sieve)
    z0s = {}; z2s = {}
    chunk = 4_000_000
    c0 = 0; c2 = 0; lo = 1; mi = 0
    while lo <= Mmax and mi < len(Ms):
        hi = min(lo + chunk - 1, Mmax)
        w = np.zeros(hi - lo + 1, dtype=np.int8)
        for p in P:
            if p > hi:
                break
            st = (-lo) % p
            w[st::p] += 1
        e0 = np.cumsum(w == 0); e2 = np.cumsum(w >= 2)
        while mi < len(Ms) and Ms[mi] <= hi:
            j = Ms[mi] - lo
            z0s[Ms[mi]] = c0 + int(e0[j]); z2s[Ms[mi]] = c2 + int(e2[j])
            mi += 1
        c0 += int(e0[-1]); c2 += int(e2[-1]); lo = hi + 1
    # tables per q
    tabs = []
    for i, q in enumerate(P):
        if i + 1 >= len(P) or q * P[i + 1] > Mmax:
            break
        Lq = Mmax // (q * P[i + 1])
        wq = omega_arr(P[:i], Lq, dtype=np.int8)
        tabs.append((pc(wq == 0).astype(np.int32), pc(wq == 1).astype(np.int32)))
    rows = []
    for M in Ms:
        Bs = 0; Bo = 0
        for i, (t0, t1) in enumerate(tabs):
            q = P[i]
            Mq = M // q
            if P[i + 1] > Mq:
                break
            hi = int(np.searchsorted(Parr, Mq, side='right'))
            L = Mq // Parr[i + 1:hi]
            z0 = t0[L].astype(np.int64); z1 = t1[L].astype(np.int64)
            g = 2 * z0 - L - i
            Bs += int(np.where(L >= q, g, -z1).sum())
            Bo += int(np.maximum(g, -z1).sum())
        rows.append((M, z0s[M], z2s[M], Bs, Bo))
    return dict(a=a, b=b, n=len(P), lam=lam, ca=cond_a(P), cb=cond_b(P), rows=rows)


def main():
    Mmax = int(float(sys.argv[1])); nsamp = int(sys.argv[2])
    lam_grid = [float(v) for v in sys.argv[3].split(',')]
    starts = [int(v) for v in sys.argv[4].split(',')]
    maxn = int(sys.argv[5])
    allp = primes_upto(400000)
    jobs = []
    for a in starts:
        lam = 0.0; gi = 0
        cnt = 0
        for p in allp:
            if p < a:
                continue
            lam += 1.0 / p; cnt += 1
            if cnt > maxn:
                break
            while gi < len(lam_grid) and lam >= lam_grid[gi]:
                jobs.append((a, p, Mmax, nsamp, 7 * a + gi)); gi += 1
            if gi >= len(lam_grid):
                break
    t0 = time.time()
    # validation of the sampled evaluator against lib9.terms on a small case
    v = run((11, 400, 200000, 40, 1))
    tr = terms([p for p in allp if 11 <= p <= 400], 200000)
    okv = all(int(tr['Bstd'][M]) == Bs and int(tr['Bopt'][M]) == Bo and int(tr['z0'][M]) == z0 and int(tr['z2'][M]) == z2
              for (M, z0, z2, Bs, Bo) in v['rows'])
    print('validation of sampled evaluator against lib9.terms:', okv, flush=True)
    with Pool(6) as pool:
        for o in pool.imap_unordered(run, jobs, chunksize=1):
            rows = o['rows']
            thin = [r for r in rows if r[2] < r[1]]
            big_thin = [r for r in thin if r[0] > 50000]
            fail_s = [r for r in thin if r[3] < 0]
            fail_o = [r for r in thin if r[4] < 0]
            neg_s = [r for r in rows if r[3] < 0]
            mn = min(rows, key=lambda r: r[4] / r[0])
            mns = min(rows, key=lambda r: r[3] / r[0])
            print('band [%d,%d] |P|=%d lam=%.4f (a)=%s (b)=%s | samples %d, thin %d (thin with M>5e4: %d, range %s) | Bstd<0 at %d samples | DICHOTOMY FAIL std %d / best %d | min Bopt/M=%.4f at M=%d ; min Bstd/M=%.4f at M=%d'
                  % (o['a'], o['b'], o['n'], o['lam'], o['ca'], o['cb'], len(rows), len(thin), len(big_thin),
                     (big_thin[0][0], big_thin[-1][0]) if big_thin else None, len(neg_s), len(fail_s), len(fail_o),
                     mn[4] / mn[0], mn[0], mns[3] / mns[0], mns[0]))
            for r in (fail_s[:3] + fail_o[:3]):
                print('    FAIL (M,z0,z2,Bstd,Bopt)=', r)
            if big_thin:
                r = min(big_thin, key=lambda r: r[4] / r[0])
                print('    thin example with smallest Bopt/M: (M,z0,z2,Bstd,Bopt)=', r)
            sys.stdout.flush()
    print('time %.1f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
