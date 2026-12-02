"""
Negative control 2 (non-strict order), using Method B's exact routines.

'weak2' criterion (deliberately wrong): accept T if V meets the CLOSED cone {x_0<=...<=x_{k-1}}
in a non-constant point (LP: gaps g >= 0, sum g = 1, equations) and the difference functionals
are pairwise distinct on V.  This is what an implementation that forgot strictness would do.
Also 'nostrict_nodistinct' for completeness.  Level-wise enumeration as in method_b.py.

Usage: python controls.py K [weak2|noorder]
'noorder': drop the cone condition entirely (only distinctness on V).
"""
import sys, json, time
from itertools import combinations
from method_b import triples_of, rref, in_rowspace, phase1_feasible


MODE = 'weak2'


def weak2(sys_triples, k, check_distinct=True):
    rows = []
    for (i, j, l) in sys_triples:
        r = [0] * k
        r[i] += 1; r[l] += 1; r[j] -= 2
        rows.append(r)
    if check_distinct:
        E = rref(rows, k)
        difs = []
        for (i, j, l) in sys_triples:
            d = [0] * k
            d[j] += 1; d[i] -= 1
            difs.append(d)
        for a in range(len(difs)):
            for c in range(a + 1, len(difs)):
                if in_rowspace(E, [p - q for p, q in zip(difs[a], difs[c])]):
                    return False
    if MODE == 'noorder':
        return True
    n = k - 1
    A = [[sum(r[m] for m in range(g + 1, k)) for g in range(n)] for r in rows]
    b = [0] * len(A)
    A.append([1] * n)
    b.append(1)
    return phase1_feasible(A, b)


def run(k, check_distinct=True):
    trip = triples_of(k)
    level = [(t,) for t in range(len(trip)) if weak2([trip[t]], k, check_distinct)]
    counts = {1: len(level)}
    m = 1
    best_sys = level[:1]
    while level:
        S = set(level)
        groups = {}
        for s in level:
            groups.setdefault(s[:-1], []).append(s[-1])
        nxt = []
        for pre, lasts in groups.items():
            lasts.sort()
            for a, c in combinations(lasts, 2):
                cand = pre + (a, c)
                if all((cand[:d] + cand[d + 1:]) in S for d in range(m - 1)):
                    if weak2([trip[t] for t in cand], k, check_distinct):
                        nxt.append(cand)
        m += 1
        if nxt:
            counts[m] = len(nxt)
            best_sys = nxt
        level = sorted(nxt)
    return counts, [[trip[t] for t in s] for s in best_sys[:3]]


if __name__ == '__main__':
    k = int(sys.argv[1])
    if len(sys.argv) > 2:
        MODE = sys.argv[2]
    t0 = time.time()
    c, ex = run(k)
    label = {'weak2': 'non-strict order (closed cone), distinct on V',
             'noorder': 'no order constraint at all, distinct on V'}[MODE]
    print(json.dumps({'k': k, 'control': label,
                      'counts': c, 'max': max(c), 'examples': ex, 'seconds': round(time.time() - t0, 1)}))
