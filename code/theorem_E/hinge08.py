"""The loss function Lambda of Section 9.7 and the bound  Delta(I;P) >= z2(M;P) - min(z0(M;P), Lambda(M;P)).

For a finite set P of primes and M >= 0 define recursively (P_{<q} = primes of P below q, n_q = #P_{<q}):

   Lambda(M; P) = sum over pairs q < p in P with L := floor(M/(q p)) >= 1 of
                      min( n_q + Lambda(L; P_{<q}),  z0(L; P_{<q}) ),

where z0(L; Q) = #{u <= L : no prime of Q divides u}.  (Lambda = 0 when there is no such pair.)
Claim (proved in the note by induction on M, with no hypothesis on P): for every window I of length M,

   Delta(I;P) := sum_{b in I} (omega_P(b)-1)^+ - sum_{k<=M} (omega_P(k)-2)^+  >=  z2(M;P) - min(z0(M;P), Lambda(M;P)).

So the 0/1 hinge inequality holds for (M, P) as soon as  min(z0, Lambda) <= z2.

This script computes Lambda exactly and
  (1) compares the bound with the true Delta in real windows,
  (2) searches for (M, P) with  min(z0, Lambda) > z2,
  (3) records how large Lambda/z2 gets, separately for instances with z0 > z2 ("not thick").

usage: python hinge08.py family [size] [seed]     family = small | rand | band | tune | allprimes
"""
import sys, random, itertools
from hinge01 import primes_upto, crt_window

sys.setrecursionlimit(100000)


class Inst:
    def __init__(self, M, P):
        self.M = M
        self.P = sorted(P)
        P = self.P
        s = len(P)
        self.s = s
        # cum0[i][L] = z0(L; P[:i]) for L <= Lcap[i]; Lcap[i] = largest L at which prefix i is ever queried
        self.Lcap = [0] * (s + 1)
        for i in range(s):
            if i + 1 < s:
                self.Lcap[i] = M // (P[i] * P[i + 1])
        self.Lcap[s] = M
        Lmax = max(self.Lcap[:s]) if s else 0
        self.cum0 = []
        pref = bytearray(Lmax + 1)
        for i in range(s):
            cap = self.Lcap[i]
            c = [0] * (cap + 1)
            a = 0
            for u in range(1, cap + 1):
                if pref[u] == 0:
                    a += 1
                c[u] = a
            self.cum0.append(c)
            q = P[i]
            for u in range(q, Lmax + 1, q):
                pref[u] += 1
        self.memo = {}

    def z0(self, L, i):
        """z0(L; P[:i]) for L <= Lcap[i]"""
        return self.cum0[i][L]

    def lam(self, L, i):
        """Lambda(L; P[:i])"""
        if i < 2 or L < self.P[0] * self.P[1]:
            return 0
        key = (L, i)
        v = self.memo.get(key)
        if v is not None:
            return v
        P = self.P
        tot = 0
        for a in range(i - 1):                    # q = P[a]
            q = P[a]
            if q * P[a + 1] > L:
                break
            for b in range(a + 1, i):             # p = P[b]
                L2 = L // (q * P[b])
                if L2 == 0:
                    break
                z = self.cum0[a][L2]
                if a == 0:
                    t = 0
                else:
                    t = a + self.lam(L2, a)
                tot += t if t < z else z
        self.memo[key] = tot
        return tot


def top_counts(M, P):
    om = bytearray(M + 1)
    for p in P:
        for u in range(p, M + 1, p):
            om[u] += 1
    z0 = om.count(0) - 1
    z1 = om.count(1)
    z2 = M - z0 - z1
    F = sum((t - 2) * om.count(t) for t in range(3, max(om) + 1))
    return z0, z2, F


def delta_window(M, x, P, F):
    cnt = bytearray(M + 1)
    for p in P:
        first = (-x) % p
        if first == 0:
            first = p
        for i in range(first, M + 1, p):
            cnt[i] += 1
    return sum((t - 1) * cnt.count(t) for t in range(2, max(cnt) + 1)) - F


def make(fam, size, rng):
    out = []
    if fam == "small":
        pr = primes_upto(31)
        for M in list(range(8, 90)) + list(range(90, size + 1, 13)):
            for k in range(2, len(pr) + 1):
                for P in itertools.combinations(pr, k):
                    out.append((M, list(P)))
        return out
    if fam == "allprimes":
        for M in (10 ** 3, 3 * 10 ** 3, 10 ** 4, 3 * 10 ** 4, 10 ** 5, 3 * 10 ** 5):
            if M > size:
                break
            pr = primes_upto(M)
            for a in (1, 2, 3, 6, 12, 30, 100):
                P = [p for p in pr if p > a]
                if len(P) >= 2:
                    out.append((M, P))
        return out
    pr = primes_upto(1000)
    for _ in range(size):
        if fam == "rand":
            M = rng.randint(30, 60000)
            k = rng.randint(2, min(len(pr), rng.choice([3, 4, 6, 10, 20, 60, 150])))
            P = sorted(rng.sample(pr, k))
        elif fam == "band":
            b = rng.choice(pr[4:])
            a = rng.choice([1, 2, 3, 4, 6, int(b ** (1 / 3)), int(b ** 0.4), int(b ** 0.5), int(b ** 0.7), b // 2])
            P = [p for p in pr if a < p <= b]
            M = int(max(30, min(300000, rng.choice([b * b * 1.5, b ** 2.5, b ** 3, b ** 3 * 4, rng.uniform(100, 3e5)]))))
        else:
            b = rng.choice([p for p in pr if p >= 20])
            lam = rng.uniform(0.6, 1.6)
            s, band = 0.0, []
            for p in reversed([p for p in pr if p <= b]):
                if s >= lam:
                    break
                band.append(p)
                s += 1.0 / p
            P = sorted(band)
            M = int(min(300000, b ** rng.uniform(1.5, 3.3)))
        if len(P) >= 2:
            out.append((M, P))
    return out


def main():
    fam = sys.argv[1] if len(sys.argv) > 1 else "small"
    size = int(sys.argv[2]) if len(sys.argv) > 2 else 150
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rng = random.Random(seed)
    inst = make(fam, size, rng)
    n = fail = 0
    win = win_fail = 0
    lam_gt_z2 = 0
    worst_all = None       # largest Lambda/z2 over all instances with z2 > 0
    worst_nt = None        # same among not-thick instances
    examples = []
    for idx, (M, P) in enumerate(inst):
        z0, z2, F = top_counts(M, P)
        I = Inst(M, P)
        L = I.lam(M, len(I.P))
        n += 1
        if L > z2:
            lam_gt_z2 += 1
        if min(z0, L) > z2:
            fail += 1
            if len(examples) < 8:
                examples.append((M, P if len(P) <= 12 else (P[0], "...", P[-1], len(P)), z0, z2, L))
        if z2 > 0:
            r = L / z2
            tag = (round(r, 4), M, P if len(P) <= 10 else (P[0], "...", P[-1], len(P)), z0, z2, L)
            if worst_all is None or r > worst_all[0]:
                worst_all = tag
            if z0 > z2 and (worst_nt is None or r > worst_nt[0]):
                worst_nt = tag
        if fam != "small" or idx % 41 == 0:
            for mode in ("rand", "centre", "spread"):
                Pw = P if len(P) <= 40 else P[:40]
                x = crt_window(M, Pw, rng, mode)
                dl = delta_window(M, x, P, F)
                win += 1
                if dl < z2 - min(z0, L):
                    win_fail += 1
    print("family %s: %d instances" % (fam, n))
    print("  (1) windows tested: %d ; Delta below the bound z2 - min(z0, Lambda): %d" % (win, win_fail))
    print("  (2) instances with min(z0, Lambda) > z2: %d ;  instances with Lambda > z2: %d" % (fail, lam_gt_z2))
    print("  (3) largest Lambda/z2 overall: %s" % (worst_all,))
    print("      largest Lambda/z2 among not-thick instances: %s" % (worst_nt,))
    for e in examples:
        print("      FAIL:", e)


if __name__ == "__main__":
    main()
