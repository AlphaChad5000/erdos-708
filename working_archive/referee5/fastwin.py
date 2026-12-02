"""Fast per-window test used by the exhaustive and adversarial searches.

For a fixed window length M, for every composite k <= M the neighbourhood
N(k) in I = {x+1..x+M} depends only on (x+1) mod per(k), where per(k) is the
lcm of the facet divisors k/p.  We tabulate it (as a bitmask over positions)
and keep it only where |N(k)| <= cap (cap = 17): an element of a Hall
violator X with |N(X)| <= 17 must have |N(k)| <= 17.

A window is 'clean' if the set C(x) of all such k has a matching into I
saturating C(x).  Clean  =>  no violator X with |N(X)| <= 17 in that window
(so no violator of size <= 18 whatever A is).  The property depends only on
x mod PERIOD, PERIOD = lcm of per(k) over the k that are candidates for at
least one residue.
"""
from r5lib import prime_factors, lcm, max_matching, union_mask, min_violator_size


class Fast:
    def __init__(self, M, cap=17):
        self.M = M
        self.cap = cap
        K = []
        for k in range(4, M + 1):
            pf = prime_factors(k)
            if pf == [k]:
                continue                      # primes: N = I, |N| = M; handled separately
            # rigorous prefilter: |A(k/p)| >= floor(pM/k) in every window
            if any((p * M) // k > cap for p in pf):
                continue
            facets = [k // p for p in pf]
            per = 1
            for d in facets:
                per = lcm(per, d)
            table = []
            mind = 10 ** 9
            for r in range(per):              # r = (x+1) mod per
                m = 0
                for d in facets:
                    for j in range((-r) % d, M, d):
                        m |= 1 << j
                c = m.bit_count()
                if c <= cap:
                    table.append(m)
                    mind = min(mind, c)
                else:
                    table.append(0)
            if mind <= cap:
                K.append((mind, k, per, table))
        K.sort()
        self.K = [(k, per, table) for _, k, per, table in K]
        self.period = 1
        for k, per, table in self.K:
            self.period = lcm(self.period, per)

    def cands(self, x):
        s = x + 1
        ks = []
        ms = []
        for k, per, table in self.K:
            m = table[s % per]
            if m:
                ks.append(k)
                ms.append(m)
        return ks, ms

    def check(self, x):
        """None if clean; else dict describing the non-matchable candidate set."""
        s = x + 1
        used = 0
        for k, per, table in self.K:
            m = table[s % per]
            if m:
                free = m & ~used
                if not free:
                    break
                used |= free & -free
        else:
            return None
        ks, ms = self.cands(x)
        size, viol = max_matching(ms)
        if viol is None:
            return None
        msize, sub = min_violator_size(ms, limit=18)
        return {"M": self.M, "x": x,
                "reached": sorted(ks[i] for i in viol),
                "reached_N": union_mask(ms, viol).bit_count(),
                "min_violator_size_le18": msize,
                "min_violator": sorted(ks[i] for i in sub) if sub else None}
