# Lemma P by brute force, (O1), (O2), and every e(p, p~) and floor used in Steps 5 and 6.
import math
import numpy as np


def lemmaP():
    # Direct: all d < d' <= DMAX, all M with both progressions able to have >= 13 elements and
    # |A(d)| possibly < 24 (if floor(M/d) >= 24 the claim is trivial), all x mod lcm(d,d').
    DMAX = 60
    worst = None
    npairs = 0
    ncases = 0
    tight = []
    for d in range(1, DMAX + 1):
        for d2 in range(d + 1, DMAX + 1):
            # need M >= 12*d2+1 for 13 multiples of d2; trivial if M >= 24*d
            Mlo = 12 * d2 + 1
            Mhi = 24 * d - 1
            if Mlo > Mhi:
                continue
            npairs += 1
            l = math.lcm(d, d2)
            x = np.arange(l, dtype=np.int64)
            for M in range(Mlo, Mhi + 1):
                c1 = (x + M) // d - x // d
                c2 = (x + M) // d2 - x // d2
                c3 = (x + M) // l - x // l
                ok = (c1 >= 13) & (c2 >= 13)
                if not ok.any():
                    continue
                un = (c1 + c2 - c3)[ok]
                ncases += int(ok.sum())
                mn = int(un.min())
                if worst is None or mn < worst[0]:
                    worst = (mn, d, d2, M)
                if mn == 24 and len(tight) < 8:
                    xi = int(x[ok][int(np.argmin(un))])
                    tight.append((d, d2, M, xi))
    print("Lemma P brute force: d<d'<=%d, pairs with a non-trivial M-range: %d, (M,x) cases with both >=13: %d" % (DMAX, npairs, ncases))
    print("   minimum |A(d) u A(d')| found:", worst, " examples with union exactly 24 (d,d',M,x):", tight)
    # also with trivial range excluded check claim for M >= 24d: |A(d)| >= 24
    # table of the proof: u, max v, N lower bound, g
    for u in range(2, 30):
        best = None
        for v in range(1, u):
            if math.gcd(u, v) != 1:
                continue
            N = max(13, (12 * u) // v)   # N >= floor(12u/v) and N >= 13
            g = N - -(-N // u)
            if best is None or g < best[0]:
                best = (g, v, N)
        if u <= 8 or best[0] < 11:
            print("   u=%d: worst v=%d, N>=%d, g>=%d" % (u, best[1], best[2], best[0]))


def O1O2():
    mn1 = min(sum(1 for i in range(17) if (a + 2 * i) % 3 == 0 or (a + 2 * i) % 5 == 0) for a in range(1, 2 * 15 * 7 + 1, 2))
    mn2 = min(sum(1 for i in range(19) if (a + 2 * i) % 5 == 0 or (a + 2 * i) % 7 == 0) for a in range(1, 2 * 35 * 3 + 1, 2))
    print("(O1) min over all starts of #(3|t or 5|t) among 17 consecutive odd t:", mn1)
    print("(O2) min over all starts of #(5|t or 7|t) among 19 consecutive odd t:", mn2)
    # sharper variants (does the lemma have slack?)
    mn1b = min(sum(1 for i in range(16) if (a + 2 * i) % 3 == 0 or (a + 2 * i) % 5 == 0) for a in range(1, 211, 2))
    mn2b = min(sum(1 for i in range(18) if (a + 2 * i) % 5 == 0 or (a + 2 * i) % 7 == 0) for a in range(1, 211, 2))
    print("   (with 16 resp. 18 odd integers the minima are %d and %d)" % (mn1b, mn2b))


def evals():
    def e(p, pt, q):
        n = (p * q) // pt
        return n, n - -(-n // p)
    print("e(p,p~) = n - ceil(n/p), n = floor(p q*/p~):")
    for q, lst in ((17, [(7, 11), (5, 7), (3, 5), (3, 7), (2, 3), (2, 5)]), (19, [(5, 7), (5, 11), (5, 13), (3, 5), (3, 7), (2, 3), (2, 5), (2, 7)])):
        for p, pt in lst:
            n, ev = e(p, pt, q)
            print("   q*=%d p=%d p~=%d: n=%d e=%d" % (q, p, pt, n, ev))
    # exact minimum number of elements of A(p~ delta/p) outside L over all windows (scale delta/p = 1):
    # multiples of p~ in a window of length M >= q*·p, M < 23p... count those not divisible by p.
    print("Step 6 floors: floor(7*13/11) =", (7 * 13) // 11, " floor(7*13/13) =", 7, " floor(11*13/13) =", 11, " 143/7 =", 143 / 7)
    print("Step 6: 2^(a-1) > 143/3 =", 143 / 3, "-> 2^(a-1) >= 64, m >= 128 < 154")
    print("m_3(13), m_4(13) used in Step 6: see c1_counting log (2 and 1)")


if __name__ == "__main__":
    lemmaP()
    O1O2()
    evals()
