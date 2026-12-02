"""Is the failure of the weight-decreasing order a matter of prime SIZE?
Band weights on primes in (A, B), many random windows, several M.
  python band_test.py
"""
import math, random
from wlib import Instance, primes_upto, order_increasing, order_decreasing_weight

D = 2520


def run(Z, M, x, order, rule):
    inst = Instance(Z, D, M, x)
    hs = inst.hinge_sides()
    recs, tot = inst.groups(order(inst.Z), rule)
    gap = min((r['worst'][0] for r in recs if r['worst'] is not None), default=0)
    neg = sum(min(0, r['win'] - r['kept']) for r in recs) / D
    return gap, neg, (hs['rhs'] - hs['lhs']) / D, hs['lhs'] / D


def main():
    rng = random.Random(7)
    band = [q for q in primes_upto(199) if q > 29]
    fams = {
        '0/1 band (29,200)': {q: D for q in band},
        'band rising 0.9..1 (heavier = larger)': {q: round(D * (0.9 + 0.1 * math.log(q / 31) / math.log(199 / 31))) for q in band},
        'band falling 1..0.9 (heavier = smaller)': {q: round(D * (1.0 - 0.1 * math.log(q / 31) / math.log(199 / 31))) for q in band},
        'band rising 0.4..0.6': {q: round(D * (0.4 + 0.2 * math.log(q / 31) / math.log(199 / 31))) for q in band},
    }
    small = primes_upto(29)
    for nm, base in [('HS-tied', None), ('HS-rising', 'r'), ('HS-falling', 'f')]:
        Z = {}
        for q in band:
            t = math.log(q / 31) / math.log(199 / 31)
            Z[q] = D if base is None else round(D * ((0.9 + 0.1 * t) if base == 'r' else (1.0 - 0.1 * t)))
        for q in small:
            Z[q] = max(1, round(D * math.log(q) / math.log(10 ** 5 ** 0.45) / 2))
        fams[nm + ' (band ~1, small primes log-weighted)'] = Z
    orders = {
        'size-increasing,tail': (order_increasing, 'tail'),
        'size-increasing,last': (order_increasing, 'last'),
        'weight-decreasing,tail': (lambda Z: order_decreasing_weight(Z, 'dec'), 'tail'),
        'weight-decreasing(tie inc),tail': (lambda Z: order_decreasing_weight(Z, 'inc'), 'tail'),
        'size-increasing,shift': (order_increasing, 'shift'),
        'weight-decreasing,shift': (lambda Z: order_decreasing_weight(Z, 'dec'), 'shift'),
        'size-increasing,hyb': (order_increasing, 'hyb'),
        'size-increasing,mix': (order_increasing, 'mix'),
    }
    import sys
    Ms = [int(float(v)) for v in sys.argv[1:]] or [3 * 10 ** 4, 10 ** 5, 3 * 10 ** 5]
    for M in Ms:
        for fname, Z in fams.items():
            stats = {o: [0, 0, 0.0] for o in orders}   # fails(thr), fails(integrated), worst neg
            nwin = 12
            h2min = None
            for t in range(nwin):
                x = rng.randrange(10 ** 40)
                for oname, (of, rule) in orders.items():
                    gap, neg, h2, lhs = run(Z, M, x, of, rule)
                    st = stats[oname]
                    st[0] += gap < 0
                    st[1] += neg < 0
                    st[2] = min(st[2], neg)
                    h2min = h2 if h2min is None else min(h2min, h2)
            line = f'M={M:>7d} {fname:40s} H2 margin>={h2min:9.1f} |'
            for oname in orders:
                f1, f2, wn = stats[oname]
                line += f' {oname}: {f1}/{nwin} thr, {f2}/{nwin} int (worst {wn:.0f}) |'
            print(line, flush=True)


if __name__ == '__main__':
    main()
