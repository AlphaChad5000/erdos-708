"""
weight_order/wtest.py -- compare orders / drop rules on actual windows.

  python wtest.py sanity                 identities on random small instances
  python wtest.py compare M [seed]       weight families x windows, report per order
"""
import sys, math, random
import numpy as np
from wlib import (Instance, primes_upto, centred_N, order_increasing,
                  order_decreasing_weight)

D = 2520


def fam_log(P, X):
    """z_q = log q / log X on primes < P (needs X >= P-ish so z <= 1)."""
    return {q: min(D, round(D * math.log(q) / math.log(X))) for q in primes_upto(P - 1)}


def fam_hs(P0, P1, X):
    """log q / log X below P0, weight 1 on [P0, P1)."""
    Z = fam_log(P0, X)
    for q in primes_upto(P1 - 1):
        if q >= P0:
            Z[q] = D
    return Z


def fam_uniform(P, zeta):
    return {q: round(D * zeta) for q in primes_upto(P - 1)}


def fam_decreasing(P, c):
    return {q: min(D, round(D * c / math.log(q))) for q in primes_upto(P - 1)}


def fam_random(P, rng, lo=0.0, hi=1.0):
    return {q: round(D * rng.uniform(lo, hi)) for q in primes_upto(P - 1)}


def fam_logsmall_constlarge(P0, P1, X, kappa):
    Z = fam_log(P0, X)
    for q in primes_upto(P1 - 1):
        if q >= P0:
            Z[q] = round(D * kappa)
    return Z


ORDERS = {
    'G(inc,last)': (lambda Z: order_increasing(Z), 'last'),
    'inc,tail': (lambda Z: order_increasing(Z), 'tail'),
    'dec,tail': (lambda Z: order_decreasing_weight(Z, 'dec'), 'tail'),
    'dec,last': (lambda Z: order_decreasing_weight(Z, 'dec'), 'lastall'),
    'inc,shift': (lambda Z: order_increasing(Z), 'shift'),
    'inc,hyb': (lambda Z: order_increasing(Z), 'hyb'),
    'inc,mix': (lambda Z: order_increasing(Z), 'mix'),
}


def analyse(Z, M, x, orders=ORDERS, verbose=False):
    inst = Instance(Z, D, M, x)
    hs = inst.hinge_sides()
    res = {'H2_margin': (hs['rhs'] - hs['lhs']) / D, 'lhs': hs['lhs'] / D,
           'rhs': hs['rhs'] / D, 'n2': hs['n2']}
    for name, (of, rule) in orders.items():
        recs, tot = inst.groups(of(inst.Z), rule)
        assert tot['win'] == hs['rhs'], (name, tot['win'], hs['rhs'])
        assert tot['all'] == hs['all1'], (name, tot['all'], hs['all1'])
        assert tot['kept'] >= hs['lhs'], (name, tot['kept'], hs['lhs'])
        if rule in ('shift', 'hyb', 'mix'):      # these drop exactly min(1, (w-1)^+) per k
            assert tot['kept'] == hs['lhs'], (name, tot['kept'], hs['lhs'])
        mingap = min((r['worst'][0] for r in recs if r['worst'] is not None), default=0)
        maxshare = max((r['share'] for r in recs), default=0.0)
        neg = sum(min(0, r['win'] - r['kept']) for r in recs) / D
        slack = (tot['kept'] - hs['lhs']) / D
        res[name] = dict(mingap=mingap, maxshare=maxshare, negsum=neg, slack=slack,
                         nsrc=sum(r['kept'] for r in recs) / D)
        if verbose:
            bad = [r for r in recs if r['worst'] is not None and r['worst'][0] < 0]
            for r in bad[:5]:
                print('   ', name, 'group', r['p'], r['j'], 'L', r['L'], 'worst', r['worst'])
    return res


def sanity():
    rng = random.Random(1)
    for t in range(40):
        P = rng.choice([8, 12, 20, 30])
        Z = fam_random(P, rng)
        M = rng.randint(50, 3000)
        x = rng.choice([0, rng.randrange(10 ** 6), rng.randrange(10 ** 30),
                        centred_N(M, primes_upto(P)) - (M - 1) // 2 - 1])
        r = analyse(Z, M, x)
    print('sanity: identities hold on 40 random instances')
    # brute-force check of one group's counts against a direct computation
    Z = {2: 1500, 3: 2000, 5: 900, 7: 2520}
    M, x = 400, 12345
    inst = Instance(Z, D, M, x)
    order = order_decreasing_weight(Z)
    recs, _ = inst.groups(order, 'tail')
    pos = {q: i for i, q in enumerate(order)}

    def v(n, q):
        c = 0
        while n % q == 0:
            n //= q; c += 1
        return c
    for r in recs:
        p, j, L = r['p'], r['j'], r['L']
        if r['worst'] is None:
            continue
        gap, T, Hc, Sc = r['worst']
        Hs = [q for q in Z if pos[q] < pos[p]]
        Ts = [q for q in Z if pos[q] > pos[p]]
        wH = lambda n: sum(Z[q] * v(n, q) for q in Hs)
        Hb = sum(1 for b in range(x + 1, x + M + 1) if b % p ** j == 0 and wH(b // p ** j) > T)
        Sb = sum(1 for u in range(1, L + 1)
                 if wH(u) > T and (v(u, p) + 1) * Z[p] + sum(Z[q] * v(u, q) for q in Ts) > D)
        assert (Hb, Sb) == (Hc, Sc), (p, j, Hb, Sb, Hc, Sc)
        nchk = globals().get("nchk", 0) + 1; globals()["nchk"] = nchk
    print('sanity: brute-force group counts agree in', globals().get('nchk', 0), 'groups')


def compare(M, seed=0):
    rng = random.Random(seed)
    fams = []
    for X in [M ** 0.3, M ** 0.4, M ** 0.5]:
        for P in [30, 60, 120]:
            if X >= P:
                fams.append((f'log P={P} X=M^{math.log(X)/math.log(M):.1f}', fam_log(P, X)))
    for (P0, P1) in [(20, 200), (40, 400)]:
        fams.append((f'HS P0={P0} P1={P1}', fam_hs(P0, P1, M ** 0.45)))
    for zeta in [0.3, 0.45, 0.55, 0.7]:
        fams.append((f'uniform {zeta} P=60', fam_uniform(60, zeta)))
    for c in [0.7, 1.0, 1.5]:
        fams.append((f'decreasing c={c} P=60', fam_decreasing(60, c)))
    for kappa in [0.1, 0.3, 0.5]:
        fams.append((f'logsmall/const {kappa}', fam_logsmall_constlarge(30, 300, M ** 0.4, kappa)))
    for t in range(4):
        fams.append((f'random P=40 #{t}', fam_random(40, rng)))
    for name, Z in fams:
        P = max(Z) + 1
        for wname, x in [('centred', centred_N(M, primes_upto(P)) - (M - 1) // 2 - 1),
                         ('random', rng.randrange(10 ** 40))]:
            r = analyse(Z, M, x)
            line = f"{name:28s} {wname:8s} H2margin={r['H2_margin']:12.1f} lhs={r['lhs']:10.1f} |"
            for o in ORDERS:
                d = r[o]
                line += f" {o}: gap={d['mingap']:6d} share={d['maxshare']:5.2f} neg={d['negsum']:9.1f} |"
            print(line, flush=True)


if __name__ == '__main__':
    if sys.argv[1] == 'sanity':
        sanity()
    elif sys.argv[1] == 'compare':
        compare(int(float(sys.argv[2])), int(sys.argv[3]) if len(sys.argv) > 3 else 0)
