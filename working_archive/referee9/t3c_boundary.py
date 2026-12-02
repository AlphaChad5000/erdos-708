# term-by-term claims of Theorem C exactly at the boundary of (a) / (b), and just outside.
import sys
from fractions import Fraction
from multiprocessing import Pool
from lib9 import primes_upto
from t3_terms import summarise

SETS = [('a-boundary', 2, 23), ('a-violating', 2, 29), ('a-boundary', 3, 107), ('a-violating', 3, 109),
        ('a-boundary', 5, 337), ('a-violating', 5, 347), ('a-boundary', 7, 853), ('a-violating', 7, 857),
        ('a-boundary', 11, 1621), ('a-violating', 11, 1627),
        ('b-boundary', 3, 31), ('b-violating', 3, 37), ('b-boundary', 5, 233), ('b-violating', 5, 239),
        ('b-boundary', 7, 983), ('b-violating', 7, 991), ('b-boundary', 11, 3251), ('b-violating', 11, 3253),
        ('b-boundary', 13, 7907), ('b-violating', 13, 7919)]

if __name__ == '__main__':
    Mmax = int(sys.argv[1])
    allp = primes_upto(8000)
    jobs = [([p for p in allp if a <= p <= b], Mmax) for (_, a, b) in SETS]
    with Pool(6) as pool:
        res = pool.map(summarise, jobs, chunksize=1)
    for (tag, a, b), o in zip(SETS, res):
        print('%-12s primes %d..%d lam=%.5f (a)=%s (b)=%s totals_ok=%s | s_a: min G-term %s, min G\'-term %s, first negative %s | s_b: min G-term %s, min G\'-term %s, first negative %s | M with Bstd<0: %d ; dichotomy fails std/best: %d/%d'
              % (tag, a, b, o['lam'], o['a'], o['b'], o['tot_ok'], o['min_a_G'], o['min_a_Gp'], o['first_neg_a'],
                 None if o['min_b_G'] is None else Fraction(o['min_b_G'], o['D']), None if o['min_b_Gp'] is None else Fraction(o['min_b_Gp'], o['D']),
                 None if o['first_neg_b'] is None else o['first_neg_b'][:4] + (str(Fraction(o['first_neg_b'][4], o['D'])),),
                 o['n_neg_std'], o['n_fail_std'], o['n_fail_opt']))
