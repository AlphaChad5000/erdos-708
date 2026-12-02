"""General weights: the two-sided recursion of Section 9.8 (exploration).

Weights are z_p = c_p / D with integers 1 <= c_p <= D.  For an integer n let c(n) = sum of c_p over the primes p of P
dividing n (no multiplicity).  The hinge inequality (H_2) in these units is

      sum_{k<=M} (c(k) - 2D)^+  <=  sum_{b in I} (c(b) - D)^+ .

For a window J of length L, a prefix Q of P (in increasing order of the primes) and an integer j >= 0 put
      N_J(j; Q) = #{v in J : c_Q(v) >= j+1}.
Exact identity (the prime at which the partial sums, taken in increasing order of the primes, first reach j+1):
      N_J(j; Q) = sum_{q in Q} #{v in J/q : j+1-c_q <= c_{Q_<q}(v) <= j}
                = sum_{q in Q} ( [ |J/q| if j < c_q else N_{J/q}(j-c_q; Q_<q) ]  -  N_{J/q}(j; Q_<q) ).
From it, by induction on L, two-sided bounds  N_L(j) - lam_minus <= N_J(j) <= N_L(j) + lam_plus  with

  lam_minus(L,j;Q) = min( N_L(j;Q),  sum_{q<=L} min( B_q , [j>=c_q] lam_minus(L/q, j-c_q; Q_<q) + lam_plus(L/q, j; Q_<q) ) )
  lam_plus (L,j;Q) = min( L - N_L(j;Q), sum_q min( L/q + 1 - B_q , 1 + [j>=c_q] lam_plus(L/q, j-c_q; Q_<q) + lam_minus(L/q, j; Q_<q) ) )

where L/q = floor(L/q) and B_q is the value of the q-term for the initial segment [1, L/q].  Finally

  Delta(I) = sum_p sum_{j=D-c_p}^{D-1} ( N_{I/p}(j; P_<p) - N_{L_p}(j+D; P_<p) )
          >= sum_p sum_{j=D-c_p}^{D-1} ( N_{L_p}(j) - N_{L_p}(j+D) - lam_minus(L_p, j; P_<p) )   =:  BOUND(M; P, c).

This script computes BOUND and compares it (a) with 0, (b) with the true minimum of Delta over every window position
(small sets only).

usage: python hinge12.py exh [D]      exhaustive windows, small sets, random weights with denominator D (default 2,3,4,6)
       python hinge12.py big [D] [n]  BOUND >= 0 ?  on larger instances
"""
import sys, random, itertools
from hinge01 import primes_upto

sys.setrecursionlimit(1000000)


class W:
    def __init__(self, M, P, c, D):
        order = sorted(range(len(P)), key=lambda t: P[t])
        self.P = [P[t] for t in order]
        self.c = [c[t] for t in order]
        self.M, self.D = M, D
        P, c = self.P, self.c
        s = len(P)
        self.s = s
        # prefix i is queried at lengths <= M // P[i]; the full prefix (i = s) is not needed
        self.cap = [M // P[i] for i in range(s)]
        top = max(self.cap) if s else 0
        cur = [0] * (top + 1)                      # c_{P[:i]}(u)
        J = 2 * D
        self.cum = []                              # cum[i][j][L] = #{u<=L : c_{P[:i]}(u) >= j+1}, j < 2D
        for i in range(s):
            cap = self.cap[i]
            tabs = [[0] * (cap + 1) for _ in range(J)]
            acc = [0] * J
            for u in range(1, cap + 1):
                v = cur[u]
                if v > J:
                    v = J
                for j in range(v):
                    acc[j] += 1
                for j in range(J):
                    tabs[j][u] = acc[j]
            self.cum.append(tabs)
            q = P[i]
            ci = c[i]
            for u in range(q, top + 1, q):
                cur[u] += ci
        self.mm = {}
        self.mp = {}

    def N(self, L, j, i):
        return self.cum[i][j][L]

    def lam_minus(self, L, j, i):
        if i == 0 or L == 0:
            return 0
        key = (L, j, i)
        v = self.mm.get(key)
        if v is not None:
            return v
        P, c = self.P, self.c
        cap = self.cum[i][j][L]
        tot = 0
        for a in range(i):
            q = P[a]
            if q > L:
                break
            L2 = L // q
            ca = c[a]
            second = self.cum[a][j][L2]
            if j < ca:
                B = L2 - second
                t = 0
            else:
                B = self.cum[a][j - ca][L2] - second
                t = self.lam_minus(L2, j - ca, a)
            if B:
                t += self.lam_plus(L2, j, a)
                tot += B if B < t else t
            if tot >= cap:
                break
        if tot > cap:
            tot = cap
        self.mm[key] = tot
        return tot

    def lam_plus(self, L, j, i):
        if i == 0:
            return 0
        key = (L, j, i)
        v = self.mp.get(key)
        if v is not None:
            return v
        P, c = self.P, self.c
        cap = L - self.cum[i][j][L]
        tot = 0
        for a in range(i):
            q = P[a]
            L2 = L // q
            if L2 == 0:
                tot += i - a                      # every remaining prime contributes exactly 1
                break
            ca = c[a]
            second = self.cum[a][j][L2]
            if j < ca:
                B = L2 - second
                t = 1
            else:
                B = self.cum[a][j - ca][L2] - second
                t = 1 + self.lam_plus(L2, j - ca, a)
            t += self.lam_minus(L2, j, a)
            room = L2 + 1 - B
            tot += room if room < t else t
            if tot >= cap:
                break
        if tot > cap:
            tot = cap
        self.mp[key] = tot
        return tot

    def bound(self):
        """returns (BOUND, gain, loss) in units of 1/D"""
        P, c, D, M = self.P, self.c, self.D, self.M
        gain = loss = 0
        for i in range(self.s):
            Lp = M // P[i]
            if Lp == 0:
                break
            for j in range(D - c[i], D):
                n1 = self.cum[i][j][Lp]
                gain += n1 - self.cum[i][j + D][Lp]
                lm = self.lam_minus(Lp, j, i)
                loss += lm if lm < n1 else n1
        return gain - loss, gain, loss


def hinge_sides(M, P, c, D, x):
    cnt = [0] * (M + 1)
    for p, cp in zip(P, c):
        first = (-x) % p
        if first == 0:
            first = p
        for i in range(first, M + 1, p):
            cnt[i] += cp
    return sum(v - D for v in cnt if v > D)


def left_side(M, P, c, D):
    cnt = [0] * (M + 1)
    for p, cp in zip(P, c):
        for i in range(p, M + 1, p):
            cnt[i] += cp
    return sum(v - 2 * D for v in cnt if v > 2 * D), sum(v - D for v in cnt if v > D)


def run_exh(Ds):
    rng = random.Random(3)
    pr = primes_upto(23)
    for D in Ds:
        cases = viol = neg = 0
        tight = None
        for k in range(2, 7):
            for P in itertools.combinations(pr, k):
                N = 1
                for p in P:
                    N *= p
                if N > 120000:
                    continue
                for rep in range(2):
                    c = [rng.randint(1, D) for _ in P]
                    top = 130
                    val = [0] * (N + top + 1)
                    for p, cp in zip(P, c):
                        for u in range(p, N + top + 1, p):
                            val[u] += cp
                    pre = [0] * (N + top + 1)
                    acc = 0
                    for b in range(1, N + top + 1):
                        if val[b] > D:
                            acc += val[b] - D
                        pre[b] = acc
                    for M in (12, 20, 30, 42, 60, 77, 90, 105, 120):
                        l2, l1 = left_side(M, list(P), c, D)
                        mn = min(pre[x + M] - pre[x] for x in range(N)) - l2
                        w = W(M, list(P), c, D)
                        b, g, ls = w.bound()
                        cases += 1
                        if g != l1 - l2:
                            print("  GAIN MISMATCH", M, P, c, g, l1 - l2)
                        if mn < b:
                            viol += 1
                            if viol <= 5:
                                print("  BOUND ABOVE TRUE MIN", D, M, P, c, "true", mn, "bound", b)
                        if b < 0:
                            neg += 1
                        if tight is None or b < tight[0]:
                            tight = (b, M, P, c, "true min", mn, "gain", g, "loss", ls)
        print("D=%d: %d cases (every window position); bound above the true minimum: %d; bound negative: %d" % (D, cases, viol, neg))
        print("     smallest bound:", tight)


def run_big(Ds, n):
    rng = random.Random(4)
    pr = primes_upto(400)
    for D in Ds:
        cases = neg = 0
        worst = None
        for _ in range(n):
            kind = rng.choice(("rand", "band", "small"))
            if kind == "rand":
                P = sorted(rng.sample(pr, rng.randint(3, 25)))
            elif kind == "band":
                b = rng.choice(pr[6:])
                a = rng.choice([1, 2, 4, 6, 10, int(b ** 0.5)])
                P = [p for p in pr if a < p <= b][:45]
            else:
                P = pr[:rng.randint(3, 14)]
            if len(P) < 2:
                continue
            mode = rng.choice(("uniform", "random", "twolevel", "decr", "incr"))
            if mode == "uniform":
                v = rng.randint(1, D)
                c = [v] * len(P)
            elif mode == "random":
                c = [rng.randint(1, D) for _ in P]
            elif mode == "twolevel":
                c = [rng.choice((1, D)) for _ in P]
            elif mode == "decr":
                c = [max(1, D - (t * D) // len(P)) for t in range(len(P))]
            else:
                c = [min(D, 1 + (t * D) // len(P)) for t in range(len(P))]
            M = rng.choice([200, 600, 2000, 6000, 20000])
            w = W(M, P, c, D)
            b, g, ls = w.bound()
            cases += 1
            if b < 0:
                neg += 1
                if neg <= 6:
                    print("  NEGATIVE BOUND D=%d M=%d P=%s c=%s gain=%d loss=%d" % (D, M, P if len(P) <= 14 else (P[0], P[-1], len(P)), c if len(c) <= 14 else mode, g, ls))
            if g and (worst is None or ls / g > worst[0]):
                worst = (round(ls / g, 3), M, (P[0], P[-1], len(P)), mode, g, ls)
        print("D=%d: %d instances; bound negative in %d; largest loss/gain: %s" % (D, cases, neg, worst))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "exh"
    Ds = [int(sys.argv[2])] if len(sys.argv) > 2 else [1, 2, 3, 4, 6]
    if mode == "exh":
        run_exh(Ds)
    else:
        run_big(Ds, int(sys.argv[3]) if len(sys.argv) > 3 else 150)
