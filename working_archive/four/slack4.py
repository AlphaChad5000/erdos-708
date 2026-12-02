"""slack4.py -- how much room does the four-factor certificate have?
For prime p, weights c_r/D (r < p), threshold t, length L (order: decreasing weight, ties by size):
  NS    = #{k <= L : k counted (heaviest prime heavy, or two heaviest primes light with weight >= t+1) and
           (k is p-smooth or has >= 3 prime factors below p)}                  -- the room
  LOSS  = sum over pieces of min(z0, |Q| + Lambda)                              -- what Theorem D can lose
  LOSSU = sum over pieces of min(z0, min(z0,|Q|) + U)                           -- the same with Lambda replaced by U
(H4) follows from LOSS <= NS.  Prints the largest LOSS/NS and LOSSU/NS.
Usage: python slack4.py seed ntrials PMAX mode     mode: rand | eq (equal weights, all pairs are edges) | mix"""
import sys, random
from functools import lru_cache
from weak import Sieve, primes_upto
sys.setrecursionlimit(100000)
class SieveU(Sieve):
    def __init__(self, Hs):
        Sieve.__init__(self, Hs); self.U = lru_cache(maxsize=None)(self._U)
    def _U(self, M, k):
        Hs = self.Hs; s = 0
        for b in range(1, k):
            if Hs[0] * Hs[b] > M: break
            for a in range(b):
                Lqp = M // (Hs[a] * Hs[b])
                if Lqp < 1: break
                s += min(a, self.z0(Lqp, a)) + self.U(Lqp, a)
        return s
def analyse(p, c, t, L):
    small = primes_upto(p - 1)
    wtd = sorted((r for r in small if c[r] > 0), key=lambda r: (-c[r], r))
    sieves = {}
    def sv(k):
        if k not in sieves: sieves[k] = SieveU(sorted(wtd[:k]))
        return sieves[k]
    loss = lossU = N = 0
    def piece(l, k):
        nonlocal loss, lossU, N
        if l <= 0: return
        s = sv(k); z = s.z0(l, k); N += z
        loss += min(z, k + s.lam(l, k)); lossU += min(z, min(z, k) + s.U(l, k))
    for i, r in enumerate(wtd):
        if c[r] >= t + 1: piece(L // r, i)
        else:
            for k in range(i, len(wtd)):
                r2 = wtd[k]
                if c[r] + c[r2] >= t + 1: piece(L // (r * r2), k)
    src = 0
    for u in range(p, L + 1):
        m = u; w = 0; om = 0
        for r in small:
            while m % r == 0: m //= r; w += c[r]; om += 1
            if om > 2: break
        if m > 1 and om <= 2 and w >= t + 1: src += 1
    return N - src, loss, lossU, src
if __name__ == "__main__":
    rnd = random.Random(int(sys.argv[1])); NT = int(sys.argv[2]); PMAX = int(sys.argv[3]); mode = sys.argv[4]; D = 12
    PR = [q for q in primes_upto(PMAX) if q >= 5]
    best = None; bestU = None; n = 0; bad = 0; badU = 0
    for _ in range(NT):
        p = rnd.choice(PR); small = primes_upto(p - 1)
        e = rnd.uniform(1.0, 4.2); L = min(int(p ** e), 300000)
        if mode == "eq": a = rnd.randrange(1, D + 1); c = {r: a for r in small}; ts = [min(D - 1, 2 * a - 1), a - 1, a] if a < D else [D - 1]
        elif mode == "rand": c = {r: rnd.randrange(0, D + 1) for r in small}; ts = [rnd.randrange(D) for _ in range(3)]
        else:
            a = rnd.randrange(1, D); b = rnd.randrange(1, D); y = rnd.choice(small)
            c = {r: (a if r < y else b) for r in small}; ts = sorted(set([a + b - 1, 2 * a - 1, 2 * b - 1, a - 1, b - 1]) & set(range(D)))
        for t in ts:
            if t < 0 or t >= D: continue
            NS, loss, lossU, src = analyse(p, c, t, L)
            if src == 0: continue
            n += 1
            if loss > NS: bad += 1
            if lossU > NS: badU += 1
            r1 = loss / max(NS, 1); r2 = lossU / max(NS, 1)
            if best is None or r1 > best[0]: best = (round(r1, 3), p, L, t, sorted(set(c.values())), NS, loss, src)
            if bestU is None or r2 > bestU[0]: bestU = (round(r2, 3), p, L, t, sorted(set(c.values())), NS, lossU, src)
    print("mode %s: %d cases; LOSS > NS in %d, LOSSU > NS in %d" % (mode, n, bad, badU))
    print("   largest LOSS/NS  (ratio, p, L, t, weights, NS, LOSS, sources):", best)
    print("   largest LOSSU/NS (ratio, p, L, t, weights, NS, LOSSU, sources):", bestU)
