"""Every tree greedy (= every order of the primes) fails for p = 19, on explicit windows.

For an order whose last prime is r, the block of the class n = r is
   V(r) = #{j in J/r : j free of S} - #{t <= L//r : t free of S, t not 19-smooth},
S = the six other primes below 19.  For each r we find the smallest l and a window
K of length l (by scanning one period of prod S) with V < 0, put J = r*K (so
L = r*l and x = r*(start of K) - r), and check on that window:
  * the tree greedy of an order ending in r fails (some block negative, gm capped types),
  * the exact-first greedies 'small' and 'fewfut' succeed,
  * (M) holds (maximum matching on actual integers, verify.py).
"""
import numpy as np
import gm, verify
from treegreedy import tree_greedy_fails, Blocks

P = [2, 3, 5, 7, 11, 13, 17]


def worst_window(S, ell):
    prodS = 1
    for r in S:
        prodS *= r
    n = 2 * prodS + ell + 2
    ok = np.ones(n, dtype=bool)
    for r in S:
        ok[::r] = False
    cs = np.concatenate([[0], np.cumsum(ok)])
    # window [y+1, y+ell], y in [0, prodS)
    cnt = cs[np.arange(prodS) + ell + 1] - cs[np.arange(prodS) + 1]
    y = int(np.argmin(cnt))
    return y, int(cnt[y])


def need(S, ell, p=19):
    c = 0
    for t in range(1, ell + 1):
        if any(t % r == 0 for r in S):
            continue
        u = t
        for q in P:
            while u % q == 0:
                u //= q
        if u > 1:
            c += 1
    return c


if __name__ == "__main__":
    for r in P:
        S = [q for q in P if q != r]
        found = None
        for ell in range(max(19, -(-323 // r)), 1200):   # L = r*l >= 323: all primes < 19 visible, caps >= 1
            y, have = worst_window(S, ell)
            nd = need(S, ell)
            if have < nd:
                found = (ell, y, have, nd)
                break
        if not found:
            print("r=%d: no failing length below 1200" % r)
            continue
        ell, y, have, nd = found
        L = r * ell
        x = r * y          # J = {x+1, ..., x+L}, J/r = {y+1, ..., y+ell}
        inst = gm.Inst(19, L)
        w = inst.window(x)
        order = S[::-1] + [r]      # any order of S, then r last
        neg = tree_greedy_fails(w, order)
        ef = {rule: gm.greedy(w, rule)['unserved'] for rule in ("small", "fewfut", "pressure")}
        ver = verify.run(19, L, x, "small")
        print("r=%2d: l=%d, window J/r = [%d, %d] has %d integers free of S, needs %d; L=%d x=%d"
              % (r, ell, y + 1, y + ell, have, nd, L, x))
        print("      tree greedy (order %s) negative blocks (value, class): %s" % (order, neg[:6]))
        print("      exact-first greedies unserved: %s; integer replay of 'small': %s"
              % (ef, ver))
        print("      an order chosen for this window with all blocks >= 0:", Blocks(w).adaptive())
