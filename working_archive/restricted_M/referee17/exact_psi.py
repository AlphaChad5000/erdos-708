"""
Referee 17: my own exact counter for Psi_p(x) = #{n <= x : every prime factor of n is < p}.

Meet in the middle, organised by batches of query points (different loop order from settle_M):
the primes below p are split into P1 (the first k1) and P2 (the rest); for a sorted batch Q of
query points,  Psi(Q_i) = sum_{m2 P2-smooth} #{m1 P1-smooth : m1 <= Q_i // m2}.
The outer loop runs over chunks of m2 values; each chunk is handled by one thread (numpy releases
the GIL in floor_divide and searchsorted), and contributes searchsorted(S1, Q // m2) for all Q.
Everything is uint64; all values used are < 2^64.
"""
import numpy as np, math, time, sys
from concurrent.futures import ThreadPoolExecutor

def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i*i::i] = False
    return np.nonzero(s)[0].tolist()

def gen_smooth(primes, xmax):
    arr = np.array([1], dtype=np.uint64)
    for q in primes:
        parts = [arr]
        cur = arr
        lim = np.uint64(xmax // q)
        while True:
            cur = cur[cur <= lim]
            if cur.size == 0:
                break
            cur = cur * np.uint64(q)
            parts.append(cur)
        arr = np.concatenate(parts)
    arr.sort(kind="stable")
    return arr

class ExactPsi:
    def __init__(self, p, xmax, cap1=1.6e8, k1=None, verbose=True):
        assert xmax < 2 ** 64
        self.p = p
        self.primes = [q for q in primes_upto(p) if q < p]
        t0 = time.time()
        if k1 is None:
            k1 = 1
            S1 = gen_smooth(self.primes[:1], xmax)
            while k1 < len(self.primes):
                nxt = gen_smooth(self.primes[:k1 + 1], xmax)
                if nxt.size > cap1:
                    break
                S1 = nxt; k1 += 1
        else:
            S1 = gen_smooth(self.primes[:k1], xmax)
        self.k1 = k1
        self.S1 = S1
        self.S2 = gen_smooth(self.primes[k1:], xmax)
        self.xmax = xmax
        if verbose:
            print(f"[ExactPsi p={p} xmax={xmax:.3e}] P1 = first {k1} primes (<= {self.primes[k1-1]}), "
                  f"|S1| = {S1.size:,}, |S2| = {self.S2.size:,}, built {time.time()-t0:.1f}s", flush=True)

    def psi_batch(self, xs, threads=24, chunk=2000):
        xs = [int(x) for x in xs]
        uniq = sorted(set(x for x in xs if x >= 1))
        if not uniq:
            return {x: 0 for x in xs}
        assert uniq[-1] <= self.xmax
        Q = np.array(uniq, dtype=np.uint64)
        n2 = int(np.searchsorted(self.S2, Q[-1], side="right"))
        S1, S2 = self.S1, self.S2
        sub = max(1, 2_000_000 // Q.size)
        def work(s):
            m2 = S2[s:min(n2, s + chunk)]
            acc = np.zeros(Q.size, dtype=np.int64)
            for j in range(0, m2.size, sub):
                blk = m2[j:j + sub]
                M = Q[None, :] // blk[:, None]
                acc += np.searchsorted(S1, M.ravel(), side="right").reshape(M.shape).sum(axis=0)
            return acc
        tot = np.zeros(Q.size, dtype=np.int64)
        with ThreadPoolExecutor(threads) as ex:
            for acc in ex.map(work, range(0, n2, chunk)):
                tot += acc
        res = {u: int(c) for u, c in zip(uniq, tot)}
        return {x: (res[x] if x >= 1 else 0) for x in xs}

def primes_in(lo, hi):
    return [r for r in primes_upto(hi) if r >= lo]

def exact_SHA(counter, L, ts):
    """Exact S, H, A for the centred window at each t (needs t < p^2)."""
    p = counter.p
    a = (L - 1) // 2; a2 = L - 1 - a
    tmax = max(ts)
    assert tmax < p * p
    rs = primes_in(p, tmax + 1)
    pts = [L, a, a2] + [L // t for t in ts] + [L // r for r in rs] + [a // r for r in rs] + [a2 // r for r in rs]
    t0 = time.time()
    V = counter.psi_batch(pts)
    out = {}
    for t in ts:
        X = L // t
        PX = V[X]
        S = sum(max(V[L // r] - PX, 0) for r in rs)
        G = lambda y: max(V[y] - PX, 0) + sum(max(V[y // r] - PX, 0) for r in rs)
        H = G(a) + G(a2) + 1
        A = V[L] - PX
        out[t] = dict(S=S, H=H, A=A, X=X)
    return out, time.time() - t0

if __name__ == "__main__":
    # self-test against a direct sieve count
    import random
    for p in [61, 113, 151]:
        xmax = 3 * 10 ** 6
        small = [q for q in primes_upto(p) if q < p]
        rem = np.arange(xmax + 1, dtype=np.int64)
        for q in small:
            while True:
                mask = (rem % q == 0) & (rem > 0)
                if not mask.any():
                    break
                rem[mask] //= q
        smooth = (rem == 1); smooth[0] = False
        cum = np.cumsum(smooth)
        for k1 in [3, 6, 10]:
            c = ExactPsi(p, xmax, k1=k1, verbose=False)
            xs = [random.randint(1, xmax) for _ in range(200)] + [1, 2, xmax]
            V = c.psi_batch(xs)
            bad = [x for x in xs if V[x] != int(cum[x])]
            print(f"p={p} k1={k1}: {len(xs)} points, mismatches={len(bad)}")
