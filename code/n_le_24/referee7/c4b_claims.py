# Step 4, relaxed (non-vacuous) test of the facet claims and of the Claim about f0.
# The proofs of "|A(d) cap L| <= 1", "|A(d)| <= eps+1", "d > M/12" and of the Claim use only:
#   delta = D r^g with r >= 13 prime, r*delta <= M, L = A(delta) subset H, |H| <= 23,
#   y 11-smooth composite with N(y) subset H.
# They do not use the other facets of k0 = r*delta.  So we test them for H = L u N(y):
#   for every 11-smooth y with |L u N(y)| <= 23:
#     every facet d of y: |A(d) cap L| <= 1, |A(d)| <= eps+1 (eps = |L u N(y)| - N), 12 d > M;
#     for every j0 in J coprime to 210: y ~ delta*j0  ==>  11 | y, eps = 10, N(y) \ L subset A(y/11).
# Also the eps = 10 count: closure of H = L u A(y/11) has at most 13 eleven-smooth elements.
import sys
import math
import random
import time
from engine import prog_mask, nbr_mask, window_graph, prime_factors
from c4_claims import is_smooth, smooth_list, pick_window


def main(budget, seed):
    rnd = random.Random(seed)
    t0 = time.time()
    s11 = smooth_list(11, 40)
    st = dict(windows=0, pairs=0, pairs_adj_f0=0, engineered=0, maxY_adj=0, maxX_adj=0)
    ex = []
    best = None
    while time.time() - t0 < budget:
        mode = rnd.random()
        if mode < 0.5:
            # engineered: D = w*g2, y = 121*g2*p with (w,p) in {(8,11),(5,7),(2,3)}, f0 = delta*121*s in the window
            w, p = rnd.choice([(8, 11), (8, 11), (5, 7), (2, 3)])
            g2 = rnd.choice([1, 1, 1, 2, 3, 4, 5])
            D = w * g2
            r = 13
            delta = r * D
            N = 13
            M = rnd.randint(max(N * delta, 121 * g2 * p), (N + 1) * delta - 1)
            s = rnd.choice([1, 11, 13, 17, 19, 23, 121, rnd.randint(1, 10 ** 6)])
            j0 = 121 * s
            i = rnd.randint(0, 12)
            lo = M - N * delta
            soff = rnd.randint(lo, delta - 1)
            x = delta * (j0 - i) - soff - 1
            if x < 0:
                continue
            st['engineered'] += 1
        else:
            r = rnd.choice([13, 13, 13, 17, 19])
            D = rnd.choice([d for d in s11 if d <= 24])
            g = 1
            delta = D * r
            N = rnd.choice([r, r, rnd.randint(r, 22)])
            M, x, j1 = pick_window(rnd, delta, N)
        if r * delta > M:
            continue
        st['windows'] += 1
        L = prog_mask(M, x, delta)
        N = L.bit_count()
        if N > 22 or N < 13:
            continue
        ks, nb = window_graph(M, x)
        J = [(x + 1 + i) // delta for i in range(M) if (L >> i) & 1]
        f0bits = [1 << (delta * j - x - 1) for j in J if math.gcd(j, 210) == 1]
        assert f0bits
        for y, m in zip(ks, nb):
            if not is_smooth(y, 11):
                continue
            H = L | m
            h = H.bit_count()
            if h > 23:
                continue
            st['pairs'] += 1
            eps = h - N
            for p in prime_factors(y):
                d = y // p
                Ad = prog_mask(M, x, d)
                assert (Ad & L).bit_count() <= 1, ("|A(d) cap L| > 1", M, x, delta, y, d)
                assert Ad.bit_count() <= eps + 1, ("|A(d)| > eps+1", M, x, delta, y, d)
                assert 12 * d > M
            adj = any(m & fb for fb in f0bits)
            if adj:
                st['pairs_adj_f0'] += 1
                assert y % 11 == 0, ("Claim: 11 | y fails", M, x, delta, y)
                assert eps == 10 and N == 13 and h == 23, ("Claim: eps = 10 fails", M, x, delta, y, eps)
                A11 = prog_mask(M, x, y // 11)
                assert (H & ~L) & ~A11 == 0 and A11.bit_count() == 11, ("Claim: E = A(y/11) minus L fails", M, x, delta, y)
                # eps = 10 count on H
                Y = [z for z, mz in zip(ks, nb) if mz & ~H == 0 and is_smooth(z, 11)]
                X = [z for z, mz in zip(ks, nb) if mz & ~H == 0]
                assert len(Y) <= 13 and len(X) <= 23
                if len(Y) > st['maxY_adj']:
                    st['maxY_adj'] = len(Y)
                    best = (M, x, delta, y, Y, X)
                st['maxX_adj'] = max(st['maxX_adj'], len(X))
                k0_in = (nbr_mask(M, x, r * delta) & ~H) == 0
                if len(ex) < 6:
                    ex.append((M, x, delta, y, "N(k0) subset H: %s" % k0_in))
                assert not (k0_in and len(X) > 23)
    print("T4b (Step 4 relaxed, non-vacuous):", st)
    print("   examples (M, x, delta, y adjacent to f0):", ex)
    print("   largest closure in an adjacent configuration (M,x,delta,y,Y,X):", best)


if __name__ == "__main__":
    main(float(sys.argv[1]), int(sys.argv[2]))
