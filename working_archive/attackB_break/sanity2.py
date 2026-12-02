"""Further sanity checks (reproduces the checks run interactively during the work).

  python sanity2.py
1. hs_search.cand_H (all candidates of one prime at once) == direct recount after set_offset.
2. mc_search.cand_H_upset for random generated up-sets == direct recount from exponent vectors.
3. full_allowance_ratio (Dinkelbach + min cut) == brute force over all lattice up-sets on small
   lattices, and A_low(U) <= A(U) exactly.
4. h2_search: float LHS/RHS after optimisation == exact rational recomputation on the actual
   integers x+1..x+M (x by CRT).
"""
import random
from fractions import Fraction

import numpy as np

import mlib
import hs_search as hs
import mc_search as mc
import h2_search as h2


def t1():
    rng = random.Random(3)
    bad = n = 0
    for _ in range(40):
        p = rng.choice([7, 11, 23, 41, 97])
        L = rng.randint(p + 5, 3000)
        w = mlib.Window(p, L, mlib.random_offsets(p, L, rng))
        sd = mlib.SourceData(p, L)
        j = rng.randrange(w.nq)
        Xs = sd.Xs[rng.sample(range(len(sd.Xs)), min(3, len(sd.Xs)))]
        Hm = hs.cand_H(w, j, np.log(Xs.astype(float)))
        for _ in range(10):
            a = rng.randrange(w.nc[j])
            w2 = w.copy()
            w2.set_offset(j, a)
            m = w2.smooth_parts_capped(10 ** 9)
            for xi, X in enumerate(Xs):
                n += 1
                bad += int((m > X).sum() != Hm[xi, a])
    print('1. cand_H: %d comparisons, %d mismatches' % (n, bad))


def t2():
    rng = random.Random(4)
    bad = n = 0
    for _ in range(30):
        p = rng.choice([7, 13, 23, 41])
        L = rng.randint(p * 4, 2000)
        sd = mlib.SourceData(p, L)
        lat = mlib.Lattice(sd)
        w = mlib.Window(p, L, mlib.random_offsets(p, L, rng))
        gk = rng.sample(range(len(lat.nodes)), min(4, len(lat.nodes)))
        gens = [int(lat.d[k]) for k in gk]
        gex = [lat.ex[k] for k in gk]
        j = rng.randrange(w.nq)
        Hc = mc.cand_H_upset(w, j, mc.tau_for_upset(w, gex, j))
        for _ in range(8):
            a = rng.randrange(w.nc[j])
            w2 = w.copy()
            w2.set_offset(j, a)
            H = 0
            for i in range(L):
                m = 1
                for jj, q in enumerate(w2.qs):
                    m *= q ** int(w2.V[i, jj])
                H += any(m % g == 0 for g in gens)
            n += 1
            bad += int(H != Hc[a])
    print('2. cand_H_upset: %d comparisons, %d mismatches' % (n, bad))


def t3():
    rng = random.Random(9)
    bad = n = 0
    for _ in range(200):
        p = rng.choice([5, 7, 11, 13, 23])
        L = rng.randint(p * 3, p * 14)
        sd = mlib.SourceData(p, L)
        lat = mlib.Lattice(sd)
        nn = len(lat.nodes)
        if nn > 13:
            continue
        aown = mlib.owner_counts(lat)
        offs = mlib.random_offsets(p, L, rng) if rng.random() < 0.6 else mlib.centred_offsets(p, L, rng.randrange(L))
        w = mlib.Window(p, L, offs)
        posl, maxpos = mlib.host_structure(lat, w.V)
        single, groups = mlib.build_groups(lat, maxpos, L)
        lam, best = mlib.full_allowance_ratio(lat, single, groups, aown)
        dfc, _ = mlib.closure_min(lat, single, groups, Fraction(1))
        bb = None
        bdef = 0
        for mask in range(1, 1 << nn):
            U = [k for k in range(nn) if mask >> k & 1]
            Us = set(U)
            if not all(ch in Us for k in U for (j, ch) in lat.children[k]):
                continue
            c = mlib.upset_counts(lat, single, groups, U)
            Al = int(sum(aown[k] for k in U))
            r = Fraction(c['S'] + Al - c['H'], Al)
            bb = r if bb is None else max(bb, r)
            bdef = max(bdef, c['S'] - c['H'])
            gens = [int(lat.d[k]) for k in mlib.minimal_elements(lat, U)]
            Aex = sum(1 for e in sd.smooth_sorted if any(int(e) % g == 0 for g in gens))
            assert Al <= Aex
        n += 1
        bad += int(bb != lam) + int(Fraction(bdef) != dfc)
    print('3. rho_low and deficit vs brute force over all up-sets: %d cases, %d mismatches' % (n, bad))


def t4():
    rng = random.Random(3)
    bad = 0
    for _ in range(6):
        M = rng.choice([200, 500, 1000])
        z, fam = h2.init_weights(M, 'mix', rng)
        st = h2.H2State(M, z)
        for j in range(st.nq):
            st.set_offset(j, rng.randrange(st.nc[j]))
        st.recompute()
        import time
        h2.optimise(st, rng, 20, time.time())
        # round weights to 1/10^6 in the float state as well, then compare exactly
        for j in range(st.nq):
            st.set_weight(j, round(float(st.z[j]) * 10 ** 6) / 10 ** 6)
        st.recompute()
        el, er, x, zr = h2.exact_check(st, D=10 ** 6)
        if abs(float(el) - st.lhs()) > 1e-6 or abs(float(er) - st.rhs()) > 1e-6:
            bad += 1
        print('   M=%d %s: float LHS=%.6f RHS=%.6f exact LHS=%.6f RHS=%.6f (x has %d digits)' % (
            M, fam, st.lhs(), st.rhs(), float(el), float(er), len(str(x))))
    print('4. h2 float vs exact on actual integers: %d mismatches' % bad)


if __name__ == '__main__':
    t1()
    t2()
    t3()
    t4()
