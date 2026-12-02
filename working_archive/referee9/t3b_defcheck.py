# Definition-level (pure Python, Fractions) re-computation of the terms of Theorem C,
# used to validate lib9.terms and to test the term-by-term claims independently.
import random, time
from fractions import Fraction
from lib9 import primes_upto, om, z_def, terms, cond_a, cond_b


def def_terms(P, M):
    P = sorted(P)
    t = {k: om(k, P) for k in range(1, M + 1)}
    target = sum((v - 1) * (v - 2) for v in t.values() if v >= 1)
    out = []
    tot_a = 0; tot_b = Fraction(0); bound = 0
    for i, q in enumerate(P):
        Q = P[:i]
        for p in P[i + 1:]:
            L = M // (q * p)
            if L == 0:
                continue
            ks = [k for k in range(q * p, M + 1, q * p)]
            sa = sum(t[k] - 2 for k in ks if min(r for r in P if k % r == 0) == q)
            sb = sum(Fraction(2 * (t[k] - 2), t[k]) for k in ks if t[k] >= 3)
            # the two upper bounds claimed in the proof
            ub_a = sum(L // r for r in P if r > q and r != p)
            ub_b = Fraction(2, 3) * sum(L // r for r in P if r != q and r != p)
            z0, z1, z2 = z_def(L, Q)
            d = z0 - z2
            inG = L >= q
            base = (L - i) if inG else (L - d)
            out.append((q, p, L, inG, base - sa, base - sb, sa <= ub_a, sb <= ub_b, sa, sb, d, z1))
            tot_a += sa; tot_b += sb; bound += base
    return out, target, tot_a, tot_b, bound - target


def main():
    rnd = random.Random(5)
    pool = primes_upto(120)
    t0 = time.time()
    n = 0; bad = []
    stats = dict(a_sets=0, b_sets=0, a_terms=0, b_terms=0, a_neg=0, b_neg=0, ub_bad=0, a_G_nonpos=0, Gp_s_a_nonzero=0, lib_mismatch=0)
    while time.time() - t0 < 100:
        k = rnd.randint(2, 14)
        if rnd.random() < 0.5:
            P = sorted(rnd.sample(pool[:14], min(k, 14)))
        else:
            P = sorted(rnd.sample(pool, k))
        M = rnd.randint(30, 2500)
        out, target, ta, tb, B = def_terms(P, M)
        n += 1
        if ta != target or tb != target:
            bad.append(('total', P, M, target, ta, tb))
        tr = terms(P, M)
        if int(tr['Bstd'][M]) != B:
            stats['lib_mismatch'] += 1; bad.append(('lib', P, M, int(tr['Bstd'][M]), B))
        a = cond_a(P); b = cond_b(P)
        stats['a_sets'] += a; stats['b_sets'] += b
        for (q, p, L, inG, terma, termb, uba, ubb, sa, sb, d, z1) in out:
            if not (uba and ubb):
                stats['ub_bad'] += 1; bad.append(('ub', P, M, q, p))
            if a:
                stats['a_terms'] += 1
                if terma < 0:
                    stats['a_neg'] += 1; bad.append(('a-neg', P, M, q, p, L, terma))
                if inG and terma <= 0:
                    stats['a_G_nonpos'] += 1
                if (not inG) and sa != 0:
                    stats['Gp_s_a_nonzero'] += 1
            if b:
                stats['b_terms'] += 1
                if termb < 0:
                    stats['b_neg'] += 1; bad.append(('b-neg', P, M, q, p, L, termb))
    print('instances', n, stats)
    print('violations', len(bad))
    for x in bad[:20]:
        print('  ', x)
    # explicit example outside (a) and (b): where do terms go negative?
    for P, M in (([2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37], 30030), ([2, 3, 5, 7, 11, 13], 30030), ([3, 5, 7, 11, 13, 17, 19, 23], 4000)):
        out, target, ta, tb, B = def_terms(P, M)
        na = [(q, p, L, float(x)) for (q, p, L, inG, x, y, *_r) in out if x < 0]
        nb = [(q, p, L, float(y)) for (q, p, L, inG, x, y, *_r) in out if y < 0]
        print('P=%s M=%d (a)=%s (b)=%s bound=%d ; negative s_a-terms: %d %s ; negative s_b-terms: %d %s'
              % (P, M, cond_a(P), cond_b(P), B, len(na), na[:4], len(nb), nb[:4]))


if __name__ == '__main__':
    main()
