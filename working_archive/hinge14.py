"""General weights: the plain recursion (only the caps B_q), the direct analogue of Lambda of Section 9.7.

   u_minus(L,j;Q) = sum_{q<=L} min( B_q , [j>=c_q] u_minus(L/q, j-c_q; Q_<q) + u_plus(L/q, j; Q_<q) )
   u_plus (L,j;Q) = sum_{q in Q}   ( 1 + [j>=c_q] u_plus (L/q, j-c_q; Q_<q) + u_minus(L/q, j; Q_<q) )

   LOSS(M;P,c) = sum_p sum_{j=D-c_p}^{D-1} u_minus(L_p, j; P_<p),     GAIN = sum_k min((c(k)-D)^+, D).

For D = 1 this is Lambda(M;P) and z2(M;P).  Question: is LOSS <= GAIN always?

usage: python hinge14.py [D] [n] [seed]
"""
import sys, random
from hinge01 import primes_upto
from hinge12 import W

sys.setrecursionlimit(1000000)


class W2(W):
    def lam_minus(self, L, j, i):
        if i == 0 or L == 0:
            return 0
        key = (L, j, i)
        v = self.mm.get(key)
        if v is not None:
            return v
        P, c = self.P, self.c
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
                t = self.lam_minus(L2, j - ca, a) if B else 0
            if B:
                t += self.lam_plus(L2, j, a)
                tot += B if B < t else t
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
        tot = i                                   # the "+1" of every prime of the prefix
        for a in range(i):
            q = P[a]
            L2 = L // q
            if L2 == 0:
                # below, all sub-instances have length 0: u_minus = 0, u_plus(0, j'; Q') = nu(j'; Q')
                tot += self.nu_tail(j, a, i)
                break
            ca = c[a]
            if j >= ca:
                tot += self.lam_plus(L2, j - ca, a)
            tot += self.lam_minus(L2, j, a)
        self.mp[key] = tot
        return tot

    def nu(self, j, i):
        """u_plus(0, j; P[:i]) = number of nonempty descending sequences in P[:i], all but the last of total weight <= j"""
        key = ("nu", j, i)
        v = self.mp.get(key)
        if v is not None:
            return v
        tot = 0
        for a in range(i):
            tot += 1
            if self.c[a] <= j:
                tot += self.nu(j - self.c[a], a)
        self.mp[key] = tot
        return tot

    def nu_tail(self, j, a0, i):
        tot = 0
        for a in range(a0, i):
            if self.c[a] <= j:
                tot += self.nu(j - self.c[a], a)
        return tot

    def loss_gain(self):
        P, c, D, M = self.P, self.c, self.D, self.M
        gain = loss = 0
        for i in range(self.s):
            Lp = M // P[i]
            if Lp == 0:
                break
            for j in range(D - c[i], D):
                gain += self.cum[i][j][Lp] - self.cum[i][j + D][Lp]
                loss += self.lam_minus(Lp, j, i)
        return loss, gain


def main():
    D = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 120
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rng = random.Random(seed)
    pr = primes_upto(400)
    cases = bad = 0
    worst = None
    for _ in range(n):
        kind = rng.choice(("rand", "band", "small", "band2"))
        if kind == "rand":
            P = sorted(rng.sample(pr, rng.randint(3, 22)))
        elif kind == "band":
            b = rng.choice(pr[6:])
            a = rng.choice([1, 2, 4, 6, 10, int(b ** 0.5)])
            P = [p for p in pr if a < p <= b][:40]
        elif kind == "band2":
            y = rng.choice([5, 8, 12, 20, 30, 50])
            P = [p for p in pr if y < p <= 2 * y + 6]
        else:
            P = pr[:rng.randint(3, 14)]
        if len(P) < 2:
            continue
        mode = rng.choice(("uniform", "uniform", "random", "twolevel", "decr", "incr"))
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
        if kind == "band2":
            M = rng.choice([1, 2, 3, 5]) * P[-1] ** rng.choice([2, 3]) + rng.randint(0, 50)
            M = min(M, 60000)
        else:
            M = rng.choice([200, 600, 2000, 6000, 20000])
        w = W2(M, P, c, D)
        loss, gain = w.loss_gain()
        cases += 1
        if loss > gain:
            bad += 1
            if bad <= 8:
                print("  LOSS > GAIN: D=%d M=%d P=%s c=%s loss=%d gain=%d" % (D, M, P if len(P) <= 12 else (P[0], P[-1], len(P)), c if len(c) <= 12 else mode, loss, gain))
        if gain and (worst is None or loss / gain > worst[0]):
            worst = (round(loss / gain, 3), M, (P[0], P[-1], len(P)), mode, c[:6], loss, gain)
    print("D=%d: %d instances; LOSS > GAIN in %d; largest LOSS/GAIN: %s" % (D, cases, bad, worst))


if __name__ == "__main__":
    main()
