"""Worst case for the greedy of hinge23/24 at one class n.

Serve the classes (p-smooth parts) from the largest to the smallest. When the
class n is reached, the hosts n*j (j in K = J/n, a window of length l = L/n)
may have been taken by
  (a) the classes n*s, s > 1 p-smooth: demand Phi(l/s) - 1, hosts with s | j;
  (b) classes n*u/v with v | n, 1 < v < u, gcd(u, v) = 1, u p-smooth:
      demand Phi(l*v/u) - 1, hosts with u | j.
Lemma (proved by hand): no other class larger than n can use a multiple of n.
Worst case: every v < u divides n. The largest number F of hosts that (a) and
(b) can take together is a maximum flow. The greedy cannot fail at n, whatever
the earlier choices, if l - F >= Phi(l) - 1. This script computes the slack
l - F - (Phi(l) - 1) for many windows K. A negative slack does not refute (M);
it says that a careless greedy can be led into a dead end.

  python hinge25.py PMAX SEED NWIN
"""
from __future__ import annotations

import random
import sys
from math import gcd

from hinge21 import Dinic, primes_upto


def rough_count(y, p, smooth_flag):
    # number of p-rough n <= y (including 1)
    return sum(1 for n in range(1, int(y) + 1) if smooth_flag[n] == 2 or n == 1)


def run(PMAX, seed, nwin):
    rng = random.Random(seed)
    allp = primes_upto(4 * PMAX + 10)
    worst = None
    neg = 0
    tot = 0
    for _ in range(nwin):
        p = rng.choice([q for q in allp if 7 <= q <= PMAX])
        small = [q for q in allp if q < p]
        l = rng.randrange(p, 3 * p + 1)
        # flag[n]: 1 = p-smooth, 2 = p-rough (n > 1), 0 = mixed
        flag = [0] * (l + 2)
        for n in range(1, l + 2):
            m = n
            for q in small:
                while m % q == 0:
                    m //= q
            flag[n] = 1 if m == 1 else (2 if m == n else 0)
        phi = [0] * (l + 2)
        for n in range(1, l + 2):
            phi[n] = phi[n - 1] + (1 if (flag[n] == 2 or n == 1) else 0)
        # hostile window: residues chosen prime by prime to cover as many
        # still-uncovered positions as possible (few rough or nearly rough elements)
        kind = rng.randrange(3)
        if kind == 0:
            x = rng.randrange(10 ** 12)
            K = list(range(x + 1, x + l + 1))
            div = lambda j, d: j % d == 0
            cols = None
        else:
            # positions 1..l; res[q] = residue class of the multiples of q; powers: random lift
            covered = [0] * (l + 1)
            res = {}
            order = small[:] if kind == 1 else small[::-1]
            for q in order:
                best, bc = 0, -1
                for r in range(q):
                    c = sum(1 for i in range(1, l + 1) if i % q == r and covered[i] == 0)
                    if c > bc or (c == bc and rng.random() < 0.3):
                        best, bc = r, c
                res[q] = best
                for i in range(1, l + 1):
                    if i % q == best:
                        covered[i] += 1
            x, mod = 0, 1
            for q in small:
                qa = q
                while qa <= l:
                    qa *= q
                r0 = (-res[q]) % q + q * rng.randrange(qa // q)
                while x % qa != r0 % qa:
                    x += mod
                mod *= qa
            K = list(range(x + 1, x + l + 1))
        need = phi[l] - 1
        # classes
        classes = []  # (demand, modulus)
        for s in range(2, l // p + 1):
            if flag[s] == 1:
                d = phi[l // s] - 1
                if d > 0:
                    classes.append((d, s))
        for u in range(3, l + 1):
            if flag[u] != 1:
                continue
            for v in range(2, u):
                if flag[v] == 1 and gcd(u, v) == 1 and l * v >= p * u:
                    d = phi[(l * v) // u] - 1
                    if d > 0:
                        classes.append((d, u))
        N = 2 + len(classes) + l
        G = Dinic(N)
        for i, (d, u) in enumerate(classes):
            G.add(0, 2 + i, d)
            first = (-K[0]) % u
            for t in range(first, l, u):
                G.add(2 + i, 2 + len(classes) + t, 1)
        for t in range(l):
            G.add(2 + len(classes) + t, 1, 1)
        F = G.maxflow(0, 1)
        slack = l - F - need
        tot += 1
        if slack < 0:
            neg += 1
        if worst is None or slack < worst[0]:
            worst = (slack, p, l, x, F, need)
    print("windows %d, negative slack in %d, smallest slack (slack, p, l, x, F, need): %s" % (tot, neg, worst))


if __name__ == "__main__":
    sys.setrecursionlimit(1000000)
    run(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
