"""
Independent exact search for h(k) = max |D(U)| over k-sets U of reals,
D(U) = { d > 0 : {x, x+d, x+2d} subset of U }.

Method (referee's own):
  Points x_0 < x_1 < ... < x_{k-1}.  A system T of index triples (i<j<l), each meaning
  x_i + x_l = 2 x_j, is *realisable* if some strictly increasing x satisfies all of T and the
  differences x_j - x_i (one per triple) are pairwise distinct at x.  Then |D(U)| >= |T| for
  U = {x_m}, and conversely choosing one witness triple per d in D(U) gives a realisable T with
  |T| = |D(U)|.  So h(k) = max |T| over realisable T.

  Criterion used: let V = solution space of T, K = V intersected with the closed cone
  {x_0 <= x_1 <= ... <= x_{k-1}} modulo constants.  T is realisable iff
     (a) K contains a point with all gaps x_{m+1}-x_m > 0, and
     (b) no two difference functionals coincide on V.
  (Proof in REPORT.md.)  Under (a), K spans V, so (b) is tested by evaluating the functionals on
  the extreme rays of K.

  K is kept as its exact list of extreme rays (integer vectors), updated by the double
  description method (one equation at a time, combinatorial adjacency test).  (a) <=> the union
  of the gap-supports of the extreme rays is all k-1 gaps.

  Realisability is closed under taking subsets, so a DFS over subsets in a fixed order with
  "filtered candidate lists" (each candidate individually compatible with the current node) is
  exhaustive; the bound |T| + |candidates| <= best is a valid prune.

Usage:  python hsearch.py K [--order lex|span|rev|rand:SEED] [--nodistinct] [--weak]
                             [--full] [--target B]
  --nodistinct : negative control, drop condition (b)
  --weak       : negative control, replace (a) by "K != {0}" (non-strict order allowed);
                 (b) is then tested on span(K)
  --full       : no bound pruning; enumerate every realisable system and count by size
  --target B   : start with incumbent B (prove nothing of size B+1 exists)
"""
import sys, time, random, json
from math import gcd


def triples_of(k):
    return [(i, j, l) for i in range(k) for j in range(i + 1, k) for l in range(j + 1, k)]


def order_triples(k, how):
    T = triples_of(k)
    if how == 'lex':
        return T
    if how == 'rev':
        return T[::-1]
    if how == 'span':          # widest progressions first, then by middle index
        return sorted(T, key=lambda t: (-(t[2] - t[0]), t[1], t[0]))
    if how.startswith('rand:'):
        rng = random.Random(int(how.split(':')[1]))
        T = T[:]
        rng.shuffle(T)
        return T
    raise ValueError(how)


# ---- rays are stored as point vectors x = (x_0=0, x_1, ..., x_{k-1}) with x weakly increasing.
# ---- zero mask: bit m set iff gap m (x_{m+1}-x_m) is zero.

def zmask(x):
    m = 0
    for g in range(len(x) - 1):
        if x[g + 1] == x[g]:
            m |= 1 << g
    return m


def initial_rays(k):
    # extreme rays of the closed cone of weakly increasing vectors (mod constants):
    # the step vectors e_g: x_m = 1 if m > g else 0.
    rays = []
    for g in range(k - 1):
        x = tuple(1 if m > g else 0 for m in range(k))
        rays.append((x, zmask(x)))
    return rays


def dd_add(rays, t):
    """Intersect cone(rays) with hyperplane x_i + x_l - 2 x_j = 0.  Returns (new_rays, changed)."""
    i, j, l = t
    pos = []
    neg = []
    zer = []
    for r in rays:
        x = r[0]
        s = x[i] + x[l] - 2 * x[j]
        if s > 0:
            pos.append((r, s))
        elif s < 0:
            neg.append((r, s))
        else:
            zer.append(r)
    if not pos and not neg:
        return rays, False
    new = list(zer)
    for (p, sp) in pos:
        for (q, sq) in neg:
            common = p[1] & q[1]
            adj = True
            for r in rays:
                if r is p or r is q:
                    continue
                if (r[1] & common) == common:
                    adj = False
                    break
            if not adj:
                continue
            # w = sp*q - sq*p  (both coefficients > 0); value on hyperplane = sp*sq - sq*sp = 0
            w = [sp * b - sq * a for a, b in zip(p[0], q[0])]
            g = 0
            for v in w:
                g = gcd(g, v)
            w = tuple(v // g for v in w)
            new.append((w, zmask(w)))
    return new, True


def strict_ok(rays, full):
    sup = 0
    for r in rays:
        sup |= (~r[1]) & full
    return sup == full


def sig(rays, t):
    i, j, _ = t
    return tuple(r[0][j] - r[0][i] for r in rays)


class Search:
    def __init__(self, k, order='lex', distinct=True, weak=False, full=False, target=0):
        self.k = k
        self.order = order_triples(k, order)
        self.distinct = distinct
        self.weak = weak
        self.fullenum = full
        self.best = target
        self.best_T = None
        self.best_rays = None
        self.full = (1 << (k - 1)) - 1
        self.nodes = 0
        self.dd_calls = 0
        self.by_size = {}

    def feasible(self, rays):
        if not rays:
            return False
        if self.weak:
            return True
        return strict_ok(rays, self.full)

    def extend(self, T, rays, sigs, t):
        """Try T + t.  Returns (rays', sigs') or None."""
        self.dd_calls += 1
        nr, changed = dd_add(rays, t)
        if changed and not self.feasible(nr):
            return None
        if not self.distinct:
            return (nr, None)
        if changed:
            ns = set()
            for s in T:
                ns.add(sig(nr, s))
            if len(ns) < len(T):
                return None
        else:
            ns = sigs
        st = sig(nr, t)
        if st in ns:
            return None
        ns2 = set(ns)
        ns2.add(st)
        return (nr, ns2)

    def run(self):
        k = self.k
        rays0 = initial_rays(k)
        # root candidates: every single triple is realisable (k>=3); still test.
        cands = []
        for t in self.order:
            res = self.extend([], rays0, set(), t)
            if res is not None:
                cands.append((t, res[0], res[1]))
        self.by_size[0] = 1
        self.nodes = 1
        self.rec([], cands)
        return self.best

    def rec(self, T, cands):
        nT = len(T)
        nc = len(cands)
        for idx in range(nc):
            if not self.fullenum and nT + nc - idx <= self.best:
                return
            t, rays, sigs = cands[idx]
            T2 = T + [t]
            self.nodes += 1
            self.by_size[nT + 1] = self.by_size.get(nT + 1, 0) + 1
            if nT + 1 > self.best:
                self.best = nT + 1
                self.best_T = list(T2)
                self.best_rays = rays
            # filtered candidates for the child
            child = []
            hopeless = False
            for jdx in range(idx + 1, nc):
                # child's bound can be at most (nT+1) + len(child) + (nc - jdx)
                if not self.fullenum and nT + 1 + len(child) + (nc - jdx) <= self.best:
                    hopeless = True
                    break
                u = cands[jdx][0]
                res = self.extend(T2, rays, sigs, u)
                if res is not None:
                    child.append((u, res[0], res[1]))
            if child and not hopeless:
                self.rec(T2, child)


def generic_point(rays, T, k, seed=1, tries=200):
    """Integer strictly increasing point in relint of K with distinct differences for T."""
    rng = random.Random(seed)
    for _ in range(tries):
        c = [rng.randint(1, 50) for _ in rays]
        x = [sum(ci * r[0][m] for ci, r in zip(c, rays)) for m in range(k)]
        if any(x[m + 1] <= x[m] for m in range(k - 1)):
            continue
        if any(x[i] + x[l] != 2 * x[j] for (i, j, l) in T):
            continue
        ds = [x[j] - x[i] for (i, j, l) in T]
        if len(set(ds)) == len(ds):
            g = 0
            for v in x:
                g = gcd(g, v)
            return [v // g for v in x]
    return None


def D_of(U):
    S = set(U)
    U = sorted(U)
    D = set()
    for a in range(len(U)):
        for b in range(a + 1, len(U)):
            d = U[b] - U[a]
            if U[b] + d in S:
                D.add(d)
    return D


def main():
    args = sys.argv[1:]
    k = int(args[0])
    order = 'lex'
    distinct = True
    weak = False
    full = False
    target = 0
    i = 1
    while i < len(args):
        a = args[i]
        if a == '--order':
            order = args[i + 1]; i += 2
        elif a == '--nodistinct':
            distinct = False; i += 1
        elif a == '--weak':
            weak = True; i += 1
        elif a == '--full':
            full = True; i += 1
        elif a == '--target':
            target = int(args[i + 1]); i += 2
        else:
            raise SystemExit('bad arg ' + a)
    t0 = time.time()
    S = Search(k, order, distinct, weak, full, target)
    best = S.run()
    dt = time.time() - t0
    out = {'k': k, 'order': order, 'distinct': distinct, 'weak': weak, 'full': full,
           'target_start': target, 'best': best, 'best_T': S.best_T,
           'nodes': S.nodes, 'dd_calls': S.dd_calls, 'by_size': S.by_size,
           'seconds': round(dt, 2)}
    if S.best_T is not None and distinct and not weak:
        U = generic_point(S.best_rays, S.best_T, k)
        out['witness_U'] = U
        if U is not None:
            D = sorted(D_of(U))
            out['witness_D'] = D
            out['witness_|D|'] = len(D)
    print(json.dumps(out))


if __name__ == '__main__':
    main()
