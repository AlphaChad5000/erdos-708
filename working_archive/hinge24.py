"""Is EVERY greedy assignment for Statement (M) successful?

Classes (p-smooth parts m) are served from the largest to the smallest; class m
takes c_m free multiples of m. hinge23.py tried three fixed rules. Here the
choice is made by adversaries:
  future   take the hosts that the most smaller classes could still use
  random   take a random subset (several trials)
If no adversary can make the greedy fail, then for every m the hosts taken by
larger classes that are not multiples of m never use up more multiples of m
than there are p-smooth numbers up to L/m (plus one), whatever they choose.

  python hinge24.py SEED NWINDOWS LMAX
"""
from __future__ import annotations

import random
import sys

import hinge23 as h


def run(seed, nwin, LMAX):
    rng = random.Random(seed)
    allp = h.primes_upto(LMAX)
    fails = {"future": 0, "random": 0}
    first = {"future": None, "random": None}
    deficits = 0
    for _ in range(nwin):
        L = rng.randrange(40, LMAX + 1)
        p = rng.choice([q for q in allp if 7 <= q <= max(7, L // 3)])
        small = [q for q in allp if q < p]
        dem = h.demands(L, small)
        classes = [m for m, _ in dem]
        kind = rng.randrange(3)
        if kind == 0:
            x = rng.randrange(10 ** 12)
        else:
            x, mod = 0, 1
            for q in small:
                qa = q
                while qa * q <= L:
                    qa *= q
                r0 = rng.randrange(qa) if kind == 1 else (qa - rng.randrange(1, min(qa, L) + 1)) % qa
                while x % qa != r0:
                    x += mod
                mod *= qa
                if mod > 10 ** 30:
                    break
        parts = [h.split(b, small)[0] for b in range(x + 1, x + L + 1)]
        exact = {}
        for s in parts:
            exact[s] = exact.get(s, 0) + 1
        if any(exact.get(m, 0) < c for m, c in dem):
            deficits += 1
        # usefulness of a host to classes below a given class
        div = [[m for m in classes if s % m == 0] for s in parts]
        for mode, trials in (("future", 1), ("random", 6)):
            for _t in range(trials):
                free = [True] * L
                bad = 0
                for m, c in dem:
                    first_i = (x // m + 1) * m - x - 1
                    cand = [i for i in range(first_i, L, m) if free[i]]
                    if len(cand) < c:
                        bad = m
                        break
                    if mode == "future":
                        cand.sort(key=lambda i: -sum(1 for mm in div[i] if mm < m))
                    else:
                        rng.shuffle(cand)
                    for i in cand[:c]:
                        free[i] = False
                if bad:
                    fails[mode] += 1
                    if first[mode] is None:
                        first[mode] = (L, p, x, bad)
                    break
    print("windows %d (with a class short of exact hosts: %d), failures %s" % (nwin, deficits, fails))
    print("first failures (L, p, x, class):", first)


if __name__ == "__main__":
    run(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
