"""
Numerical checks of the reduction in erdos709/RESULTS.md (referee's own code).

1. The f(6) >= 3 family: t = 51 (mod 840), A = {t,t+1,t+2,t+6,t+7,t+8}, offsets l=(t-2,t-1,t),
   r=(2t,2t+6), block of offsets 1..3t-1.  Build the block start by a general (non-coprime) CRT,
   list every multiple of every a in the block, and compute a maximum matching (networkx) to
   confirm there is no system of distinct multiples.  Also: which residues t mod 840 work.
2. Monotonicity: the same blocks with 1, 2, 3 extra small elements (n = 7, 8, 9) still fail.
3. The quoted small example S = {14,16,17,18,19,20}, block 790371..790411.
4. Sanity check of the Hall-violator mechanism: random sets A (|A| <= 9) and random blocks of
   length >= 3 max(A): always a perfect matching (as the argument predicts, given h(k) <= k).
"""
import sys, random, json
from math import gcd
import networkx as nx


def crt(congs):
    """congs: list of (residue, modulus).  Returns (x, M) or None if incompatible."""
    x, M = 0, 1
    for r, m in congs:
        r %= m
        g = gcd(M, m)
        if (r - x) % g:
            return None
        # solve x + M*u = r (mod m)
        m_g = m // g
        Mg = M // g
        inv = pow(Mg % m_g, -1, m_g) if m_g > 1 else 0
        u = ((r - x) // g * inv) % m_g if m_g > 1 else 0
        x = x + M * u
        M = M * m_g
        x %= M
    return x, M


def matching_size(A, lo, hi):
    """Max number of a in A that get distinct multiples in [lo, hi]."""
    G = nx.Graph()
    left = [('a', a) for a in A]
    G.add_nodes_from(left)
    for a in A:
        first = -(-lo // a) * a
        for x in range(first, hi + 1, a):
            G.add_edge(('a', a), ('x', x))
    Mt = nx.bipartite.maximum_matching(G, top_nodes=left)
    return sum(1 for v in Mt if v[0] == 'a')


def family_block(t):
    A = [t, t + 1, t + 2, t + 6, t + 7, t + 8]
    l = [t - 2, t - 1, t]
    r = [2 * t, 2 * t + 6]
    congs = []
    for li in l:
        for rj in r:
            a = rj - li
            congs.append((-li, a))
    sol = crt(congs)
    if sol is None:
        return None
    B, Mod = sol
    lo, hi = B + 1, B + 3 * t - 1
    # every multiple of every a in the block, as offsets
    offs = {}
    for a in A:
        first = -(-lo // a) * a
        offs[a] = [x - B for x in range(first, hi + 1, a)]
    return A, B, lo, hi, offs, l, r


def main():
    out = {}
    # 1. family
    ok_classes = []
    for t0 in range(840):
        t = t0 + 840 * 10  # t large enough
        if family_block(t) is not None:
            ok_classes.append(t0)
    out['t_mod_840_classes_with_CRT_solution'] = ok_classes
    rows = []
    for t in [51, 891, 1731, 51 + 840 * 7, 51 + 840 * 100, 60051, 51 + 840 * 12345]:
        fb = family_block(t)
        A, B, lo, hi, offs, l, r = fb
        allowed = set(l) | set(r)
        places = set(o for a in A for o in offs[a])
        expected = all(sorted(offs[a]) == sorted([li, rj]) for a, (li, rj) in
                       zip(A, [(l[2], r[0]), (l[1], r[0]), (l[0], r[0]), (l[2], r[1]), (l[1], r[1]), (l[0], r[1])]))
        mt = matching_size(A, lo, hi)
        row = {'t': t, 'A': A, 'block': [lo, hi], 'length': hi - lo + 1, 'max(A)': max(A),
               'ratio': round((hi - lo + 1) / max(A), 6), 'offsets_of_multiples': {a: offs[a] for a in A},
               'distinct_places': len(places), 'each_a_exactly_li_rj': expected,
               'max_matching': mt, 'no_SDR': mt < len(A)}
        # 2. monotonicity: add small elements 2, 3, 4 (not in A; max unchanged)
        # (full matching only for moderate t: a small extra element has ~3t/2 multiples in the block)
        mono = []
        for extra in ([2], [2, 3], [2, 3, 4]):
            A2 = A + extra
            if t <= 20000:
                mt2 = matching_size(A2, lo, hi)
                mono.append({'n': len(A2), 'max_matching': mt2, 'no_SDR': mt2 < len(A2), 'max': max(A2)})
            else:
                # Hall violator S = A is untouched by extra elements: |N(A)| = number of places
                mono.append({'n': len(A2), 'hall_violator_S=A_|N(S)|': len(places), 'no_SDR': len(places) < 6,
                             'max': max(A2)})
        row['monotonicity'] = mono
        rows.append(row)
    out['family'] = rows[:3] + [{k2: v for k2, v in r_.items() if k2 != 'offsets_of_multiples'} for r_ in rows[3:]]
    # 3. quoted example
    S = [14, 16, 17, 18, 19, 20]
    lo, hi = 790371, 790411
    mults = {a: [x for x in range(lo, hi + 1) if x % a == 0] for a in S}
    out['example_S14'] = {'length': hi - lo + 1, 'multiples': mults,
                          'places': sorted(set(x for v in mults.values() for x in v)),
                          'max_matching': matching_size(S, lo, hi)}
    # 4. random sanity
    rng = random.Random(709)
    fails = 0
    trials = 0
    for _ in range(20000):
        n = rng.randint(1, 9)
        M = rng.randint(n + 1, 60)
        A = rng.sample(range(2, M + 1), n - 1) + [M] if n > 1 else [M]
        A = sorted(set(A))
        L = 3 * M + rng.randint(0, 3)
        lo = rng.randint(1, 10 ** 9)
        trials += 1
        if matching_size(A, lo, lo + L - 1) < len(A):
            fails += 1
    out['random_blocks_length_ge_3max'] = {'trials': trials, 'failures': fails}
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
