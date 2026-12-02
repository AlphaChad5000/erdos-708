"""
Exact share E/A of the allowance used by centred windows, for the up-sets {m_p > X}.

Setting (as in attackB_break and HANDOFF):
  p prime; "smooth" = all prime factors < p; "rough" = no prime factor < p (1 counts as rough).
  Psi(y) = #{smooth n <= y},  Phi(y) = #{rough n <= y} (Phi(y) = 0 for y < 1).
  Centred window J = N + [-a, a'],  L = a + a' + 1,  a = floor((L-1)/2),  a' = L-1-a,
  where N is divisible by q^e > L for every prime q < p.  Then m_p(N+i) = m_p(|i|) for 0 < |i| <= a',
  and m_p(N) > X.  Up-set U = {smooth m > X},  X = floor(L/t).

  G(y) := #{u <= y : m_p(u) > X} = sum_{smooth m > X} Phi(y/m).
  Hosts H = G(a) + G(a') + 1;  sources + allowance S + A = G(L);  allowance A = Psi(L) - Psi(X).
  E := S + A - H = G(L) - G(a) - G(a') - 1.   Hall's condition for U fails  <=>  H < S  <=>  E > A.

Formula used here.  For smooth m > X we have y/m < L/X, and if L/X < p^2 every rough number
below L/X is 1 or a prime >= p.  So Phi(y/m) = [m <= y] * (1 + #{primes r >= p : r*m <= y}), and

  E = Psi(L) - Psi(a) - Psi(a') + Psi(X) - 1
      + sum_{primes r >= p} [ (Psi(L//r) - Psi(X))^+ - (Psi(a//r) - Psi(X))^+ - (Psi(a'//r) - Psi(X))^+ ].

Only values of Psi are needed.  Psi is counted exactly by meet-in-the-middle: split the primes below p
into S1 (small) and S2 (large); Psi(x) = sum over S2-smooth m2 <= x of #{S1-smooth m1 <= x // m2}.
"""
import sys, time, json, math
import numpy as np
from sympy import primerange

U64MAX = (1 << 64) - 1

def gen_smooth(primes, xmax):
    """Sorted uint64 array of all integers <= xmax whose prime factors lie in `primes` (1 included)."""
    assert xmax <= U64MAX
    arr = np.array([1], dtype=np.uint64)
    for q in primes:
        parts = [arr]
        cur = arr
        lim = np.uint64(xmax // q)
        qq = np.uint64(q)
        while True:
            cur = cur[cur <= lim] * qq
            if cur.size == 0:
                break
            parts.append(cur)
        arr = np.concatenate(parts)
    arr.sort()
    return arr

class PsiCounter:
    def __init__(self, p, xmax, k1=None, cap1=6e7, verbose=True):
        self.p = p
        self.primes = list(primerange(2, p))
        t0 = time.time()
        if k1 is None:
            # largest k1 whose S1 list up to xmax stays below cap1 (grow incrementally)
            k1 = 1
            arr = gen_smooth(self.primes[:1], xmax)
            while k1 < len(self.primes):
                nxt = gen_smooth(self.primes[:k1 + 1], xmax)
                if nxt.size > cap1:
                    break
                arr = nxt; k1 += 1
            self.S1 = arr
        else:
            self.S1 = gen_smooth(self.primes[:k1], xmax)
        self.k1 = k1
        self.S2 = gen_smooth(self.primes[k1:], xmax)
        self.xmax = xmax
        if verbose:
            print(f"  [psi p={p}] S1 = primes <= {self.primes[k1-1]} ({self.S1.size:,} numbers), "
                  f"S2 = {len(self.primes)-k1} primes ({self.S2.size:,} numbers), built in {time.time()-t0:.1f}s",
                  flush=True)

    def psi(self, x):
        x = int(x)
        if x < 1:
            return 0
        assert x <= self.xmax
        n2 = int(np.searchsorted(self.S2, np.uint64(x), side="right"))
        tot = 0
        CH = 4_000_000
        xx = np.uint64(x)
        for s in range(0, n2, CH):
            m2 = self.S2[s:min(n2, s + CH)]
            q = xx // m2
            tot += int(np.searchsorted(self.S1, q, side="right").sum())
        return tot

def centred_profile(p, L, ts, counter=None, k1=None, cap1=6e7, verbose=True):
    """Return dict t -> (E, A, E/A) for the centred window of length L, plus the counter used."""
    a = (L - 1) // 2
    a2 = L - 1 - a
    tmax = max(ts)
    assert tmax < p * p, "formula needs L/X < p^2"
    if counter is None:
        counter = PsiCounter(p, L, k1=k1, cap1=cap1, verbose=verbose)
    t0 = time.time()
    rs = list(primerange(p, int(tmax) + 2))
    cache = {}
    def P(x):
        x = int(x)
        if x not in cache:
            cache[x] = counter.psi(x)
        return cache[x]
    base = P(L) - P(a) - P(a2) - 1
    PL = {r: P(L // r) for r in rs}
    Pa = {r: P(a // r) for r in rs}
    Pa2 = {r: P(a2 // r) for r in rs}
    out = {}
    for t in ts:
        X = L // t
        PX = P(X)
        T = 0
        for r in rs:
            T += max(PL[r] - PX, 0) - max(Pa[r] - PX, 0) - max(Pa2[r] - PX, 0)
        E = base + PX + T
        A = P(L) - PX
        out[t] = (E, A, E / A)
    if verbose:
        print(f"  [profile p={p} L={L:.0e}] {len(cache)} Psi evaluations in {time.time()-t0:.1f}s", flush=True)
    return out, counter

if __name__ == "__main__":
    p = int(sys.argv[1]); L = int(float(sys.argv[2])); ts = [int(v) for v in sys.argv[3].split(",")]
    k1 = int(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4] != "auto" else None
    res, c = centred_profile(p, L, ts, k1=k1)
    for t in ts:
        E, A, r = res[t]
        print(json.dumps({"p": p, "L": str(L), "t": t, "E": E, "A": A, "E_over_A": round(r, 6)}), flush=True)
