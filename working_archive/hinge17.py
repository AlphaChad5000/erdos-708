"""Truth test, over every window position, of the two statements behind the general-weight induction.

Q a finite set of primes with integer weights c_q >= 1, c(n) = sum of c_q over q in Q dividing n.
P+(n) = largest prime factor of n (P+(1) = 1).  For a window J of L consecutive positive integers:

 (I-)   #{v in J : c(v) >= t}  >=  #{k <= L : c(k) >= t, and P+(k) is not in Q or P+(k)^2 | k}          (t >= 1)

 (*)    #{v in J : a <= c(v) <= b}  >=  #{u <= L : a <= c(u) <= b, P+(u) >= y}  -  #{u <= L : c(u) > b, P+(u) < y}
        for 0 <= a <= b and y > max Q   (tested with y = max Q + 1 and with y = the next primes).

usage: python hinge17.py [D] [seed]
"""
import sys, random, itertools
from hinge01 import primes_upto


def main():
    D = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = random.Random(seed)
    pr = primes_upto(19)
    LMAX = 140
    NMAX = 60000 + LMAX + 5
    lpf = [1] * (NMAX + 1)
    for p in range(2, NMAX + 1):
        if lpf[p] == 1:
            for u in range(p, NMAX + 1, p):
                lpf[u] = p
    casesI = badI = casesS = badS = 0
    exI, exS = [], []
    tightI = tightS = 0
    for k in range(1, 6):
        for Q in itertools.combinations(pr, k):
            N = 1
            for p in Q:
                N *= p
            if N > 60000:
                continue
            for rep in range(2 if D > 1 else 1):
                c = [rng.randint(1, D) for _ in Q]
                tot = sum(c)
                val = [0] * (N + LMAX + 1)
                for p, cp in zip(Q, c):
                    for u in range(p, N + LMAX + 1, p):
                        val[u] += cp
                # prefix counts for each level t: pre[t][x] = #{n <= x : c(n) >= t}
                pre = []
                for t in range(tot + 2):
                    a = [0] * (N + LMAX + 1)
                    s = 0
                    for x in range(1, N + LMAX + 1):
                        if val[x] >= t:
                            s += 1
                        a[x] = s
                    pre.append(a)
                qmax = Q[-1]
                Qs = set(Q)
                ys = [qmax + 1] + [p for p in primes_upto(41) if p > qmax][1:3]
                for L in (5, 8, 12, 17, 23, 30, 41, 55, 70, 90, 115, 140):
                    # minima over all windows of #{c >= t} and of every band
                    mn_ge = [min(pre[t][x + L] - pre[t][x] for x in range(N)) for t in range(tot + 2)]
                    # (I-)
                    for t in range(1, tot + 1):
                        rhs = 0
                        for u in range(2, L + 1):
                            if val[u] >= t:
                                f = lpf[u]
                                if f not in Qs or (u // f) % f == 0:
                                    rhs += 1
                        casesI += 1
                        if mn_ge[t] < rhs:
                            badI += 1
                            if len(exI) < 5:
                                exI.append((Q, c, "L=%d t=%d" % (L, t), "min=%d rhs=%d" % (mn_ge[t], rhs)))
                        elif mn_ge[t] == rhs and rhs > 0:
                            tightI += 1
                    # (*)
                    for a in range(0, tot + 1):
                        for b in range(a, tot + 1):
                            if a == 0 and b == tot:
                                continue
                            mn = min((pre[a][x + L] - pre[a][x]) - (pre[b + 1][x + L] - pre[b + 1][x]) for x in range(N))
                            for y in ys:
                                r1 = r2 = 0
                                for u in range(1, L + 1):
                                    cu = val[u]
                                    f = lpf[u]
                                    if a <= cu <= b and f >= y:
                                        r1 += 1
                                    elif cu > b and f < y:
                                        r2 += 1
                                casesS += 1
                                if mn < r1 - r2:
                                    badS += 1
                                    if len(exS) < 8:
                                        exS.append((Q, c, "L=%d band=[%d,%d] y=%d" % (L, a, b, y), "min=%d rhs=%d-%d" % (mn, r1, r2)))
                                elif mn == r1 - r2 and r1 > 0:
                                    tightS += 1
    print("D=%d  (I-): %d cases (every window position), violated %d, tight with rhs>0: %d" % (D, casesI, badI, tightI))
    for e in exI:
        print("     ", e)
    print("D=%d  (*):  %d cases, violated %d, tight with r1>0: %d" % (D, casesS, badS, tightS))
    for e in exS:
        print("     ", e)


if __name__ == "__main__":
    main()
