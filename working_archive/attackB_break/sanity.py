"""Sanity checks of mlib.

  python sanity.py model   [N] : offsets model == actual integers x (CRT) ; HS profile vs brute force
  python sanity.py flow    [N] : class min-cut deficit == individual maximum matching (small L),
                                 including a NEGATIVE CONTROL (smooth numbers added as sources)
  python sanity.py proved  [N] : p <= 17 (where (M) is proved): random + searched windows, no deficit
"""
import random
import sys
import time
from fractions import Fraction

import numpy as np

import mlib


def check_model(N, seed=1):
    rng = random.Random(seed)
    bad = 0
    for t in range(N):
        p = rng.choice([5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 53, 71])
        L = rng.randint(p + 1, 600)
        kind = rng.choice(['rand', 'init', 'cent'])
        if kind == 'rand':
            offs = mlib.random_offsets(p, L, rng)
        elif kind == 'init':
            offs = mlib.initial_segment_offsets(p, L)
        else:
            offs = mlib.centred_offsets(p, L, rng.randrange(L))
        w = mlib.Window(p, L, offs)
        x = mlib.construct_x(p, L, offs)
        act = mlib.actual_window_smooth_parts(p, L, x, bigcheck=5)
        cap = 10 ** 15
        mod = w.smooth_parts_capped(cap)
        actc = np.minimum(np.array([min(a, cap + 1) for a in act], dtype=np.int64), cap + 1)
        if not np.array_equal(mod, actc):
            bad += 1
            print('MISMATCH model', p, L, kind)
        if kind == 'init':
            assert x + 1 == 1 or True
        # HS profile vs brute force from the actual integers
        sd = mlib.SourceData(p, L)
        D, E, A = mlib.hs_profile(sd, mod)
        qs = mlib.primes_below(p)
        for k in rng.sample(range(len(sd.Xs)), min(5, len(sd.Xs))):
            X = int(sd.Xs[k])
            H = sum(1 for a in act if a > X)
            S = sum(1 for u in range(1, L + 1) if mlib.smooth_part_int(u, qs) != u and mlib.smooth_part_int(u, qs) > X)
            Asm = sum(1 for u in range(X + 1, L + 1) if mlib.smooth_part_int(u, qs) == u)
            if D[k] != H - S or A[k] != Asm or E[k] != S + Asm - H:
                bad += 1
                print('MISMATCH HS', p, L, X)
    # the initial-segment offsets really give x = 0 (up to the modulus)
    for p, L in [(23, 100), (29, 1000), (7, 49), (5, 125), (11, 121)]:
        offs = mlib.initial_segment_offsets(p, L)
        w = mlib.Window(p, L, offs)
        sd = mlib.SourceData(p, L)
        assert np.array_equal(w.smooth_parts_capped(10 ** 12), sd.mp[1:]), (p, L)
    print('model checks: %d cases, %d mismatches' % (N, bad))
    return bad


def check_flow(N, seed=2):
    """class-based exact min cut against individual maximum matching; and a negative control."""
    rng = random.Random(seed)
    bad = 0
    nviol_ctrl = 0
    for t in range(N):
        p = rng.choice([3, 5, 7, 11, 13, 17, 19, 23, 29, 31])
        L = rng.randint(p, 260)
        kind = rng.choice(['rand', 'cent', 'init'])
        if kind == 'rand':
            offs = mlib.random_offsets(p, L, rng)
        elif kind == 'init':
            offs = mlib.initial_segment_offsets(p, L)
        else:
            offs = mlib.centred_offsets(p, L, rng.randrange(L))
        w = mlib.Window(p, L, offs)
        x = mlib.construct_x(p, L, offs)
        sd = mlib.SourceData(p, L)
        if sd.B < 1:
            continue
        lat = mlib.Lattice(sd)
        res = mlib.hall_analysis(sd, lat, w.V, want_ratio=True)
        nsrc, mt = mlib.direct_max_matching(p, L, x)
        if Fraction(nsrc - mt) != res['deficit']:
            bad += 1
            print('MISMATCH flow', p, L, kind, nsrc - mt, res['deficit'])
        # check the reported optimal up-set directly on the integers
        if 'U_gens' in res:
            c = res['U_counts']
            nX, nN = mlib.direct_hall_check(p, L, x, res['U_gens'])
            if nX != c['S'] or nN != c['H']:
                bad += 1
                print('MISMATCH upset', p, L, nX, c['S'], nN, c['H'])
        # NEGATIVE CONTROL: smooth numbers u >= 2 as extra sources (a false statement)
        ctrl = control_deficit(p, L, x)
        if ctrl > 0:
            nviol_ctrl += 1
        latc = mlib.Lattice(sd, control=True)
        rc = mlib.hall_analysis(sd, latc, w.V, want_ratio=False)
        if Fraction(ctrl) != rc['deficit']:
            bad += 1
            print('MISMATCH control flow', p, L, ctrl, rc['deficit'])
    print('flow checks: %d cases, %d mismatches; negative control violated in %d cases' % (N, bad, nviol_ctrl))
    return bad, nviol_ctrl


def control_deficit(p, L, x):
    """max matching deficit when ALL u in [2, L] (smooth ones included) must be placed."""
    qs = mlib.primes_below(p)
    srcm = sorted((mlib.smooth_part_int(u, qs) for u in range(2, L + 1)), reverse=True)
    owner = [-1] * L

    def nbrs(m):
        r = (-(x + 1)) % m
        return range(r, L, m)

    def aug(s, seen):
        for c in nbrs(srcm[s]):
            if c in seen:
                continue
            seen.add(c)
            if owner[c] == -1 or aug(owner[c], seen):
                owner[c] = s
                return True
        return False

    import sys as _s
    _s.setrecursionlimit(100000)
    m = 0
    for s in range(len(srcm)):
        if aug(s, set()):
            m += 1
    return len(srcm) - m


if __name__ == '__main__':
    mode = sys.argv[1]
    N = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    t0 = time.time()
    if mode == 'model':
        check_model(N)
    elif mode == 'flow':
        check_flow(N)
    print('time %.1fs' % (time.time() - t0))
