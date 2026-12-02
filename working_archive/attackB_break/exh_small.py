"""Search-power test: exhaustive minimum of H(X) = #{b in J : m_p(b) > X} over ALL windows
(all offset combinations) for small p, L, compared with what the coordinate-descent/ILS
search of hs_search.py finds.  Also the exact (HS) margin min_J D(X) (here (M) is proved).

  python exh_small.py p L SECS_PER_X
"""
import itertools
import random
import sys
import time

import numpy as np

import mlib
import hs_search as hs


def exhaustive_minH(p, L, Xs):
    w = mlib.Window(p, L, mlib.initial_segment_offsets(p, L))
    nq = w.nq
    # columns of log contributions for every candidate of every prime
    cols = []
    for j in range(nq):
        cols.append(np.stack([w.column(j, a).astype(np.float64) * w.logq[j] for a in range(w.nc[j])]))
    lx = np.log(Xs.astype(np.float64)) + 1e-9
    best = np.full(len(Xs), 10 ** 9)
    arg = [None] * len(Xs)
    # iterate over all but the last prime, vectorise over the last
    for combo in itertools.product(*[range(w.nc[j]) for j in range(nq - 1)]):
        base = np.zeros(L)
        for j, a in enumerate(combo):
            base += cols[j][a]
        tot = base[None, :] + cols[nq - 1]           # (nc_last, L)
        for k, l in enumerate(lx):
            H = (tot > l).sum(axis=1)
            i = int(H.argmin())
            if H[i] < best[k]:
                best[k] = int(H[i])
                arg[k] = list(combo) + [i]
    return best, arg


def main():
    p, L, secs = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    sd = mlib.SourceData(p, L)
    Xs = sd.Xs
    t0 = time.time()
    best, arg = exhaustive_minH(p, L, Xs)
    nwin = 1
    for q in mlib.primes_below(p):
        nwin *= mlib.ncand(q, L)
    print('p=%d L=%d: %d windows (all offset combinations), exhaustive %.1fs' % (p, L, nwin, time.time() - t0))
    rng = random.Random(7)
    base = mlib.Window(p, L, mlib.initial_segment_offsets(p, L))
    nmiss = 0
    minD = None
    for k, X in enumerate(Xs):
        D = best[k] - sd.S_of_X[k]
        if minD is None or D < minD[0]:
            minD = (int(D), int(X), int(sd.S_of_X[k]), int(sd.A_of_X[k]))
        (val, offs, sname), ns, Xt = hs.run_target(p, L, L / X, secs, rng, sd, base, single=True)
        w = base.copy()
        for j, a in enumerate(offs):
            w.set_offset(j, a)
        Hs = int((w.smooth_parts_capped(sd.B + 1) > X).sum())
        flag = '' if Hs == best[k] else '   <-- search missed (found %d)' % Hs
        if Hs != best[k]:
            nmiss += 1
        print('  X=%3d  S=%4d A=%4d  exhaustive min H=%4d  D=%4d  E/A=%.3f  search H=%4d%s' % (
            X, sd.S_of_X[k], sd.A_of_X[k], best[k], D, (sd.EX0[k] - best[k]) / max(1, sd.A_of_X[k]), Hs, flag), flush=True)
    print('p=%d L=%d: search missed the exhaustive optimum at %d of %d thresholds; min over X of exact min_J D = %s' % (
        p, L, nmiss, len(Xs), minD))


if __name__ == '__main__':
    main()
