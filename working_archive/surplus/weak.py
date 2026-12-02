"""weak.py -- the weaker statement behind Theorem G, with a window-free certificate built only from Theorem D.

Weights z_q = c_q / D (integers 0 <= c_q <= D).  Primes of the support are ordered by decreasing weight
(ties: increasing size).  For a prime p, j >= 1, L = floor(M / p^j) and an integer t with
max(0, D - j c_p) <= t <= min(D-1, D - (j-1) c_p - 1), put H = primes before p in the order and
   U_t     = { c : w_H(c) >= t+1 }                      (a threshold up-set of H-numbers)
   Src     = #{ u <= L : w_H(u) >= t+1  and  c_p (v_p(u)+1) + w_{after p}(u) > D }   (tail heavier than 1)
(W)  every window J of L consecutive integers has at least Src elements in U_t.
(W) for all (p, j, t) implies the hinge inequality (H_2) for the weight z  (Theorem G with the longest tail of
weight <= 1 dropped instead of the last term).
Certificate: #{c in J : w_H(c) >= t+1} = sum over cores g of #{i in J/g free of Q_g},  Q_g = primes of H below P+(g),
and Theorem D gives  #{...} >= max(0, z0(l; Q_g) - |Q_g| - Lambda(l; Q_g)),  l = floor(L/g).
CERT = sum over cores of that bound.  (W) is proved for (p, j, t) whenever CERT >= Src.
"""
import sys, random
from functools import lru_cache
sys.setrecursionlimit(100000)

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[:2] = b"\0\0"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]

class Sieve:                      # z0 and Lambda for prefix sets of a sorted list of primes
    def __init__(self, Hs):
        self.Hs = Hs
        self.z0 = lru_cache(maxsize=None)(self._z0)
        self.lam = lru_cache(maxsize=None)(self._lam)
    def _z0(self, L, k):
        if L <= 0: return 0
        if k == 0: return L
        return self.z0(L, k - 1) - self.z0(L // self.Hs[k - 1], k - 1)
    def _lam(self, M, k):
        Hs = self.Hs; s = 0
        for b in range(1, k):
            if Hs[0] * Hs[b] > M: break
            for a in range(b):
                Lqp = M // (Hs[a] * Hs[b])
                if Lqp < 1: break
                s += min(self.z0(Lqp, a), a + self.lam(Lqp, a))
        return s
    def lower(self, L, k):        # Theorem D: every window of length L has >= this many integers free of Hs[:k]
        if L <= 0: return 0
        return max(0, self.z0(L, k) - k - self.lam(L, k))

ORDER = "weight"
def analyse(M, c, D, verbose=False):
    """c: dict prime -> integer weight in [0, D].  Returns (min over (p,j,t) of CERT - Src, argmin, #cases, total)."""
    supp = sorted((q for q in c if c[q] > 0 and q <= M), key=(lambda q: (-c[q], q)) if ORDER == "weight" else (lambda q: q))
    worst = None; ncase = 0; total = 0
    for i, p in enumerate(supp):
        H = supp[:i]; Hs = sorted(H); after = supp[i + 1:]
        sv = Sieve(Hs)
        j = 0
        while True:
            j += 1
            L = M // p ** j
            if L < 1: break
            tlo = max(0, D - j * c[p]); thi = min(D - 1, D - (j - 1) * c[p] - 1)
            if thi < 0: break
            if tlo > thi: continue
            wH = [0] * (L + 1); tail = [c[p]] * (L + 1)
            for h in H:
                pw = h
                while pw <= L:
                    for u in range(pw, L + 1, pw): wH[u] += c[h]
                    pw *= h
            for h in [p] + after:
                pw = h
                while pw <= L:
                    for u in range(pw, L + 1, pw): tail[u] += c[h]
                    pw *= h
            for t in range(tlo, thi + 1):
                src = sum(1 for u in range(1, L + 1) if wH[u] >= t + 1 and tail[u] > D)
                if src == 0: ncase += 1; continue
                cert = 0
                # cores: nondecreasing products of primes of Hs, weight >= t+1 first reached at the last prime
                stack = [(1, 0, 0)]                      # (g, weight, index of smallest allowed prime)
                while stack and cert < src:
                    g, wg, k0 = stack.pop()
                    for k in range(k0, len(Hs)):
                        h = Hs[k]; g2 = g * h
                        if g2 > L: break
                        w2 = wg + c[h]
                        if w2 >= t + 1: cert += sv.lower(L // g2, k)     # core g2, Q = Hs[:k]
                        else: stack.append((g2, w2, k))
                ncase += 1; total += cert - src
                if worst is None or cert - src < worst[0]: worst = (cert - src, p, j, t, L, src, cert)
                if verbose and cert < src: print("   FAIL p=%d j=%d t=%d L=%d src=%d cert=%d" % (p, j, t, L, src, cert))
    return worst, ncase

def family(name, M, D, rnd):
    P = primes_upto(M)
    if name.startswith("eq"):                  # equal weights a/D on all primes below Y
        a = int(name[2:]); Y = rnd.choice([M + 1, 50, 20, 200]); return {q: a for q in P if q < Y}
    if name == "rand": return {q: rnd.randrange(0, D + 1) for q in P}
    if name == "rand01": return {q: rnd.choice([0, D, rnd.randrange(1, D)]) for q in P}
    if name == "two": a = rnd.randrange(1, D); y = rnd.choice([5, 11, 19, 40]); return {q: (D if q < y else a) for q in P}
    if name == "two2": a = rnd.randrange(1, D); y = rnd.choice([5, 11, 19, 40]); return {q: (a if q < y else D) for q in P}
    if name == "log":                         # z_q proportional to log q, capped at 1
        import math; th = rnd.uniform(0.15, 1.5); return {q: min(D, max(1, round(D * th * math.log(q) / math.log(M)))) for q in P}
    if name == "dec": return {q: max(1, D - rnd.randrange(0, 3) - int(D * i / (len(P) + 1))) for i, q in enumerate(P)}
    if name == "inc": return {q: min(D, 1 + int(D * i / (len(P) / rnd.choice([1, 3, 10])))) for i, q in enumerate(P)}
    if name == "low": return {q: rnd.randrange(0, D // 2 + 1) for q in P}
    if name == "high": return {q: rnd.randrange(D // 2 + 1, D + 1) for q in P}
    raise ValueError(name)

if __name__ == "__main__":
    D = 12; seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1; n = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    Mmax = int(sys.argv[3]) if len(sys.argv) > 3 else 1500
    if len(sys.argv) > 4: ORDER = sys.argv[4]
    rnd = random.Random(seed)
    fams = ["eq12", "eq11", "eq9", "eq7", "eq6", "eq4", "eq3", "eq1", "rand", "rand01", "two", "two2", "log", "dec", "inc", "high", "low"]
    for f in fams:
        bad = 0; cases = 0; wmin = None
        for _ in range(n):
            M = rnd.randrange(30, Mmax)
            c = family(f, M, D, rnd)
            worst, nc = analyse(M, c, D)
            cases += nc
            if worst and (wmin is None or worst[0] < wmin[0]): wmin = worst + (M,)
            if worst and worst[0] < 0: bad += 1
        print("%-7s instances %d  (p,j,t) cases %d  instances with a failing case %d  worst (CERT-Src, p, j, t, L, Src, CERT, M) = %s"
              % (f, n, cases, bad, wmin), flush=True)
