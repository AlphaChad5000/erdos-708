# Referee: exhaustive check over ALL windows (x modulo lcm of the set) that the set
#   mode "full":   all composites <= M   (primes are adjacent to everything)
#   mode "smooth": all 11-smooth composites <= M
# has a matching into I = {x+1..x+M} in the graph k ~ b  (k/gcd(k,b) is 1 or prime).
# Own code: bitmask greedy with Kuhn fallback, brute-force Hall check on any failure.
import sys, time
from math import gcd
from multiprocessing import Pool

def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True

def adj(k, b):
    q = k // gcd(k, b)
    return q == 1 or is_prime(q)

def smooth11(k):
    for p in (2, 3, 5, 7, 11):
        while k % p == 0:
            k //= p
    return k == 1

def elements(M, mode):
    ks = [k for k in range(2, M + 1) if not is_prime(k)]
    if mode == "smooth":
        ks = [k for k in ks if smooth11(k)]
    return ks

def lcm_list(ks):
    L = 1
    for k in ks:
        L = L * k // gcd(L, k)
    return L

def kuhn(masks):
    owner = {}
    def aug(i, seen):
        mi = masks[i]
        m = mi & ~seen[0]
        while m:
            b = m & -m
            seen[0] |= b
            j = owner.get(b)
            if j is None or aug(j, seen):
                owner[b] = i
                return True
            m = mi & ~seen[0]
        return False
    for i in range(len(masks)):
        if not aug(i, [0]):
            return False
    return True

def hall_violator(masks):
    n = len(masks)
    for S in range(1, 1 << n):
        u = 0
        c = 0
        for i in range(n):
            if S >> i & 1:
                u |= masks[i]
                c += 1
        if bin(u).count("1") < c:
            return S
    return None

def work(args):
    M, mode, lo, hi = args
    ks = elements(M, mode)
    ks.sort(reverse=True)
    tabs = []
    for k in ks:
        t = []
        for r in range(k):
            m = 0
            for j in range(1, M + 1):
                if adj(k, r + j):
                    m |= 1 << (j - 1)
            t.append(m)
        tabs.append((k, t))
    nprimes = sum(1 for k in range(2, M + 1) if is_prime(k)) if mode == "full" else \
        sum(1 for p in (2, 3, 5, 7, 11) if p <= M)
    assert len(ks) + nprimes <= M
    fails = []
    nfallback = 0
    for x in range(lo, hi):
        free = -1
        ok = True
        for k, t in tabs:
            a = t[x % k] & free
            if not a:
                ok = False
                break
            free ^= a & -a
        if not ok:
            nfallback += 1
            masks = [t[x % k] for k, t in tabs]
            if not kuhn(masks):
                fails.append((x, hall_violator(masks) if len(masks) <= 22 else -1))
    return (hi - lo, nfallback, fails)

if __name__ == "__main__":
    mode = sys.argv[1]
    Mlo, Mhi = int(sys.argv[2]), int(sys.argv[3])
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 20
    tot = 0
    with Pool(nproc) as pool:
        for M in range(Mlo, Mhi + 1):
            ks = elements(M, mode)
            if not ks:
                print(f"M={M}: no composite elements"); continue
            L = lcm_list(ks)
            t0 = time.time()
            nchunks = max(1, min(nproc * 8, L // 2000 + 1))
            step = -(-L // nchunks)
            jobs = [(M, mode, a, min(L, a + step)) for a in range(0, L, step)]
            n = 0; nf = 0; fails = []
            for (c, f, fl) in pool.imap_unordered(work, jobs):
                n += c; nf += f; fails += fl
            assert n == L
            tot += n
            print(f"mode={mode} M={M} |set|={len(ks)} windows={L} greedy-fallbacks={nf} "
                  f"FAILURES={len(fails)} {fails[:5]} time={time.time()-t0:.1f}s", flush=True)
    print("total windows", tot)
