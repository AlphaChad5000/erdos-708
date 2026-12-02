"""Tree (laminar) greedies and window-adaptive orders.

For an order pi of the (visible) primes, q(n) = the prime of n that comes last in
pi and T(n) = { n*s : every prime of s is q(n) or comes after it in pi }, T(1) =
everything.  The T(n) are the subtrees of the tree parent(n) = n / q(n), so they
form a laminar family.  The *tree greedy* for pi serves the classes from the
largest down and gives class n hosts whose type lies in T(n) only.  It succeeds
iff every block value
    V(n) = #{hosts with type in T(n)} - sum of c_t over classes t in T(n)
is >= 0 (Proposition 9.23's blocks; proof in NOTES.md).  Capped types are used,
so primes in (L/p, p) are invisible (they behave as if they came last).

adaptive(win): is there an order, chosen after seeing the window, for which all
blocks are >= 0?  Dynamic programme over the sets S of primes placed so far.
"""
import itertools
import numpy as np
import gm


class Blocks:
    def __init__(self, win):
        self.win = win
        inst = win.inst
        self.inst = inst
        k = inst.k
        self.k = k
        CE, TE = inst.CE, win.TE
        self.cdiv = win.D                       # class divides type
        # equal exponent masks: EQ[c, j, t] = (TE[t, j] == CE[c, j])
        self.eq = (TE[None, :, :] == CE[:, None, :])        # C x T x k
        self.ceq = (CE[None, :, :] == CE[:, None, :])       # C x C x k   [c, c', j]
        self.cdivc = inst.CD                                 # [c, c'] = c | c'
        self.primes_of = [frozenset(j for j in range(k) if CE[c, j] > 0) for c in range(inst.C)]
        self.cache = {}

    def value(self, c, S):
        """block value of class c when the primes in S (indices) come before q(c)."""
        key = (c, S)
        if key in self.cache:
            return self.cache[key]
        win, inst = self.win, self.inst
        Sl = sorted(S)
        if Sl:
            tmask = self.cdiv[c] & np.all(self.eq[c][:, Sl], axis=1)
            cmask = self.cdivc[c] & np.all(self.ceq[c][:, Sl], axis=1)
        else:
            tmask = self.cdiv[c]
            cmask = self.cdivc[c]
        v = int(win.S[tmask].sum()) - int(inst.cdem[cmask].sum())
        self.cache[key] = v
        return v

    def order_values(self, order):
        """block values for a fixed order (list of prime indices); returns list of (value, class)."""
        pos = {j: i for i, j in enumerate(order)}
        out = []
        for c in range(self.inst.C):
            P = self.primes_of[c]
            if not P:
                continue
            last = max(P, key=lambda j: pos[j])
            S = frozenset(order[: pos[last]])
            out.append((self.value(c, S), self.inst.ms[c]))
        return out

    def adaptive(self):
        """Return an order (prime values) all of whose blocks are >= 0, or None."""
        k = self.k
        C = self.inst.C
        by_prime = {j: [c for c in range(C) if j in self.primes_of[c]] for j in range(k)}
        good = {frozenset(): []}
        frontier = [frozenset()]
        for size in range(k):
            nxt = {}
            for S in frontier:
                for r in range(k):
                    if r in S:
                        continue
                    T = S | {r}
                    if T in nxt:
                        continue
                    ok = True
                    for c in by_prime[r]:
                        if self.primes_of[c] <= T and self.value(c, S) < 0:
                            ok = False
                            break
                    if ok:
                        nxt[T] = good[S] + [r]
            good.update(nxt)
            frontier = list(nxt)
            if not frontier:
                return None
        full = frozenset(range(k))
        return [self.inst.primes[j] for j in good[full]] if full in good else None


def tree_greedy_fails(win, order_primes):
    """Classes whose block is negative for the order (given as prime values)."""
    inst = win.inst
    idx = {r: j for j, r in enumerate(inst.primes)}
    order = [idx[r] for r in order_primes if r in idx]
    B = Blocks(win)
    return [(v, m) for v, m in B.order_values(order) if v < 0]


def best_order_value(win):
    """max over orders of (min block value), by a bottleneck DP over the sets of
    primes placed so far.  Negative iff no order (chosen for this window) works."""
    B = Blocks(win)
    k, C = B.k, B.inst.C
    by_prime = {j: [c for c in range(C) if j in B.primes_of[c]] for j in range(k)}
    INF = 10 ** 9
    best = {frozenset(): INF}
    layer = [frozenset()]
    for size in range(k):
        nxt = {}
        for S in layer:
            for r in range(k):
                if r in S:
                    continue
                T = S | {r}
                v = best[S]
                for c in by_prime[r]:
                    if B.primes_of[c] <= T:
                        v = min(v, B.value(c, S))
                if v > nxt.get(T, -INF):
                    nxt[T] = v
        best.update(nxt)
        layer = list(nxt)
    return best[frozenset(range(k))]
