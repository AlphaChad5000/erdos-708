"""
Method C: brute force over integer sets, as a consistency check on the exhaustive searches.

For every k-subset U of {0..N} containing 0 and N (all N <= NMAX):
  * compute D(U) directly, track max |D(U)|;
  * for every "choice system" T (one witness triple (i,j,l) of indices per d in D(U); all
    choices if there are <= CAP of them, else CAP random ones) check that T belongs to the
    family of realisable systems enumerated by hsearch.py (full mode).  U itself realises T,
    so a miss would be a false rejection by the search.

Usage: python method_c.py K NMIN NMAX [CAP]
"""
import sys, time, json, random
from itertools import combinations, product
import hsearch


def family(k):
    # same DFS as hsearch full mode (no bound), recording every realisable system
    S = hsearch.Search(k, 'lex', True, False, True, 0)
    fam_list = []

    def rec2(T, cands):
        nc = len(cands)
        for idx in range(nc):
            t, rays, sigs = cands[idx]
            T2 = T + [t]
            fam_list.append(frozenset(T2))
            child = []
            for jdx in range(idx + 1, nc):
                u = cands[jdx][0]
                res = S.extend(T2, rays, sigs, u)
                if res is not None:
                    child.append((u, res[0], res[1]))
            if child:
                rec2(T2, child)
    rays0 = hsearch.initial_rays(k)
    cands = []
    for t in S.order:
        res = S.extend([], rays0, set(), t)
        if res is not None:
            cands.append((t, res[0], res[1]))
    rec2([], cands)
    return set(fam_list)


def main():
    k = int(sys.argv[1]); nmin = int(sys.argv[2]); nmax = int(sys.argv[3])
    cap = int(sys.argv[4]) if len(sys.argv) > 4 else 64
    t0 = time.time()
    fam = family(k)
    t1 = time.time()
    rng = random.Random(7)
    best = 0
    best_sets = []
    nsets = 0
    nchecked = 0
    misses = []
    hist = {}
    for N in range(max(nmin, k - 1), nmax + 1):
        for mid in combinations(range(1, N), k - 2):
            U = (0,) + mid + (N,)
            nsets += 1
            pos = {v: m for m, v in enumerate(U)}
            byd = {}
            for a in range(k):
                ua = U[a]
                for b in range(a + 1, k):
                    c = 2 * U[b] - ua
                    if c in pos:
                        byd.setdefault(U[b] - ua, []).append((a, b, pos[c]))
            nd = len(byd)
            hist[nd] = hist.get(nd, 0) + 1
            if nd > best:
                best = nd
                best_sets = [U]
            elif nd == best and len(best_sets) < 20:
                best_sets.append(U)
            if nd == 0:
                continue
            lists = list(byd.values())
            tot = 1
            for L in lists:
                tot *= len(L)
            if tot <= cap:
                choices = product(*lists)
            else:
                choices = (tuple(rng.choice(L) for L in lists) for _ in range(cap))
            for ch in choices:
                nchecked += 1
                if frozenset(ch) not in fam:
                    if len(misses) < 20:
                        misses.append((U, ch))
    print(json.dumps({'k': k, 'N_range': [nmin, nmax], 'family_size': len(fam),
                      'family_seconds': round(t1 - t0, 1), 'sets': nsets, 'choice_systems_checked': nchecked,
                      'misses': misses, 'max_|D|': best, 'hist_|D|': dict(sorted(hist.items())),
                      'some_max_sets': best_sets[:10], 'seconds': round(time.time() - t0, 1)}))


if __name__ == '__main__':
    main()
