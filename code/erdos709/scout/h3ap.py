"""Exact computation of h(k) = max number of distinct common differences of 3-term APs in a k-set of reals.

Used for Erdos #709 (sibling note erdos709/RESULTS.md): f(n) <= 3 holds as soon as h(j) <= j for all j <= n-1.
RESULTS.md proves h(3..6) <= 1,2,4,6 by hand and needs h(7) <= 7 for f(8) = 3.

Method (exact, rational arithmetic, no floating point):
  Points x_0 < x_1 < ... < x_{k-1}. A 3-AP is a triple i<j<l with x_i + x_l = 2 x_j; its difference is x_j - x_i.
  A set T of triples is *realisable with distinct differences* iff the subspace
        V = {x : x_i - 2x_j + x_l = 0 for (i,j,l) in T}
  (i)  meets the open cone x_0 < ... < x_{k-1}, and
  (ii) no two difference functionals of T coincide on V (i.e. their difference is not in the row space).
  Proof of sufficiency: the cone meets V in a nonempty relatively open subset of V; a nonzero functional on V
  vanishes only on a proper subspace, so a generic point of cone ∩ V has all chosen differences distinct.
  Necessity is clear. (i) is decided exactly by Fourier-Motzkin elimination on a rational basis of V.
  Depth-first search over T in increasing order with pruning by (i) and (ii) (both are inherited by subsets),
  so the search is exhaustive: the largest |T| found is exactly h(k).

Usage: python -I h3ap.py k [target]   -> prints h(k) and one extremal configuration (and node count).
         with target t: stops at the first realisable T of size t (prints it) or proves none exists.
"""
import sys, itertools
from fractions import Fraction


def rref(rows, ncols):
    """Reduced row echelon form of a list of Fraction rows. Returns (rows, pivots)."""
    M = [r[:] for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        p = None
        for i in range(r, len(M)):
            if M[i][c] != 0:
                p = i; break
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [v * inv for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    return M[:r], piv


def in_rowspace(R, piv, v):
    w = v[:]
    for row, c in zip(R, piv):
        if w[c] != 0:
            f = w[c]
            w = [a - f * b for a, b in zip(w, row)]
    return all(a == 0 for a in w)


def nullspace(R, piv, n):
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [Fraction(0)] * n
        v[f] = Fraction(1)
        for row, c in zip(R, piv):
            v[c] = -row[f]
        basis.append(v)
    return basis


def strict_feasible(G):
    """Is there y with g.y > 0 for every row g of G?  Fourier-Motzkin, exact."""
    rows = [g[:] for g in G]
    if not rows: return True
    nv = len(rows[0])
    for var in range(nv - 1, -1, -1):
        P = [r for r in rows if r[var] > 0]
        N = [r for r in rows if r[var] < 0]
        Z = [r for r in rows if r[var] == 0]
        new = Z
        for p in P:
            for q in N:
                a, b = p[var], -q[var]
                new.append([b * x + a * y for x, y in zip(p, q)])
        # drop duplicate rows (up to positive scaling) to limit blow-up
        seen = set(); rows = []
        for r in new:
            nz = next((x for x in r if x != 0), None)
            if nz is None:
                return False            # 0 > 0
            key = tuple(x / abs(nz) for x in r)
            if key not in seen:
                seen.add(key); rows.append(r)
        if not rows: return True
    return not rows


def cone_meets(R, piv, k):
    B = nullspace(R, piv, k)            # columns of x = sum y_t B_t
    if not B: return False
    G = [[B[t][i + 1] - B[t][i] for t in range(len(B))] for i in range(k - 1)]
    return strict_feasible(G)


def search(k, target=None):
    triples = [(i, j, l) for i in range(k) for j in range(i + 1, k) for l in range(j + 1, k)]
    def eq(t):
        v = [Fraction(0)] * k; i, j, l = t
        v[i] += 1; v[j] -= 2; v[l] += 1
        return v
    def dif(t):
        v = [Fraction(0)] * k; i, j, l = t
        v[j] += 1; v[i] -= 1
        return v
    E = [eq(t) for t in triples]; D = [dif(t) for t in triples]
    best = [0, None]; nodes = [0]
    sys.setrecursionlimit(10000)

    def rec(start, chosen, rows):
        nodes[0] += 1
        if len(chosen) > best[0]:
            best[0], best[1] = len(chosen), list(chosen)
            if target is not None and best[0] >= target:
                return True
        # remaining candidates cannot raise the size enough: no bound used except count
        if target is not None and len(chosen) + (len(triples) - start) < target:
            return False
        for idx in range(start, len(triples)):
            t = triples[idx]
            newrows = rows + [E[idx]]
            R, piv = rref(newrows, k)
            # (ii) differences pairwise distinct on V
            ok = True
            for c in chosen:
                if in_rowspace(R, piv, [a - b for a, b in zip(D[idx], D[c])]):
                    ok = False; break
            if not ok: continue
            # (i) cone
            if not cone_meets(R, piv, k): continue
            if rec(idx + 1, chosen + [idx], R):
                return True
        return False

    rec(0, [], [])
    return best[0], [triples[i] for i in (best[1] or [])], nodes[0]


def realise(k, T):
    """Return an explicit integer point of cone ∩ V with distinct differences (sanity check)."""
    import random
    E = []
    for (i, j, l) in T:
        v = [Fraction(0)] * k; v[i] += 1; v[j] -= 2; v[l] += 1; E.append(v)
    R, piv = rref(E, k) if E else ([], [])
    B = nullspace(R, piv, k)
    for trial in range(20000):
        y = [Fraction(random.randint(-60, 60)) for _ in B]
        x = [sum(y[t] * B[t][i] for t in range(len(B))) for i in range(k)]
        if all(x[i] < x[i + 1] for i in range(k - 1)):
            d = [x[j] - x[i] for (i, j, l) in T]
            if len(set(d)) == len(d) and all(x[i] + x[l] == 2 * x[j] for (i, j, l) in T):
                from math import lcm
                den = 1
                for v in x: den = lcm(den, v.denominator)
                xi = [int(v * den) for v in x]; m = min(xi)
                return [v - m for v in xi]
    return None


if __name__ == "__main__":
    k = int(sys.argv[1])
    target = int(sys.argv[2]) if len(sys.argv) > 2 else None
    h, T, nodes = search(k, target)
    print(f"k={k} target={target} best={h} nodes={nodes}")
    print("configuration (index triples):", T)
    pt = realise(k, T)
    print("explicit point:", pt)
    if pt:
        U = set(pt)
        ds = sorted({b - a for a in pt for b in pt if b > a and (2 * b - a) in U})
        print("distinct 3-AP differences in that set:", len(ds), ds)
