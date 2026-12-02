# Referee 6: random and adversarial windows for Theorem S''.
# For each window (x, x+M]: K = all k in [2,M] with |N(k)| <= 23; exact test "is there X with |N(X)| < |X|, |N(X)| <= 23"
# (max matching on K; if K is not saturated, DM reduction + closed-set search, see r6lib.small_violator).
# On a subsample the exact minimum surplus  min_{H, |H|<=23} |H| - #{k : N(k) subset H}  is computed as well.
# usage: python adversarial.py seed seconds [nproc]
import sys, time, random
from math import gcd
from multiprocessing import Pool
import r6lib

CAP = 23
BIG = [13, 17, 19, 23]

def lcm_upto(n):
    l = 1
    for d in range(1, n + 1):
        l = l * d // gcd(l, d)
    return l

def min_surplus(nb, cap=CAP, state_limit=60000):
    """exact min over unions H of neighbourhoods (|H|<=cap) of |H| - #closure(H); None if state limit hit."""
    ks = sorted(nb)
    seen = set()
    best = [10 ** 9, None]
    def dfs(H):
        if H in seen:
            return True
        if len(seen) >= state_limit:
            return False
        seen.add(H)
        c = sum(1 for k in ks if nb[k] & ~H == 0)
        s = H.bit_count() - c
        if s < best[0]:
            best[0], best[1] = s, H
        for k in ks:
            H2 = H | nb[k]
            if H2 != H and H2.bit_count() <= cap:
                if not dfs(H2):
                    return False
        return True
    complete = True
    for k in ks:
        if not dfs(nb[k]):
            complete = False
            break
    return best[0], complete

def gen_random(rng):
    r = rng.random()
    if r < 0.6:
        M = rng.randint(24, 400)
    elif r < 0.9:
        M = rng.randint(400, 1200)
    else:
        M = rng.randint(1200, 3000)
    s = rng.random()
    if s < 0.15:
        x = rng.randint(0, 2 * M)
    elif s < 0.5:
        x = rng.randint(0, 10 ** 15)
    else:
        L = lcm_upto(rng.choice([6, 10, 12, 16, 20, 24, 30, 40]))
        x = L * rng.randint(1, 10 ** 6) - rng.randint(0, M + 1)
    return M, max(x, 0), "random"

J0_SPECIAL = None
def j0_choices(rng, N):
    s = rng.random()
    if s < 0.25:
        c = rng.choice([30, 210, 2310, 30030])
        return c * rng.randint(1, 10 ** 5) - rng.randint(0, N)          # block containing / centred near a multiple
    if s < 0.45:
        return rng.choice([114, 2184]) + rng.randint(-N, 13) + 2310 * rng.randint(0, 10 ** 5)
    if s < 0.6:
        return rng.randint(1, 3)                                         # window next to 0
    if s < 0.8:
        return rng.randint(1, 3000)
    return rng.randint(1, 10 ** 9)

DELTAS = [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 21, 22, 24, 25, 26, 27, 28, 30, 32, 33, 34, 35,
          36, 38, 39, 40, 42, 44, 45, 48, 49, 50, 52, 54, 55, 56, 60, 63, 64, 65, 66, 70, 72, 75, 77, 78, 80, 81, 84,
          88, 90, 91, 96, 98, 99, 100, 104, 110, 117, 121, 143, 169]

def window_for(delta, N, j0, rng, Mmin=None):
    """window with exactly N multiples of delta, cofactors j0..j0+N-1, length M >= Mmin."""
    lo_lo, lo_hi = (j0 - 1) * delta + 1, j0 * delta
    hi_lo, hi_hi = (j0 + N - 1) * delta, (j0 + N) * delta - 1
    for _ in range(20):
        s = rng.random()
        lo = lo_hi if s < 0.25 else (lo_lo if s < 0.5 else rng.randint(lo_lo, lo_hi))
        s = rng.random()
        hi = hi_lo if s < 0.25 else (hi_hi if s < 0.5 else rng.randint(hi_lo, hi_hi))
        M = hi - lo + 1
        if Mmin is None or M >= Mmin:
            return M, lo - 1
    return None

def gen_delta(rng):
    delta = rng.choice(DELTAS) if rng.random() < 0.8 else rng.randint(2, 200)
    q = rng.choice(BIG)
    N = rng.randint(q, 23) if rng.random() < 0.7 else q
    j0 = max(1, j0_choices(rng, N))
    w = window_for(delta, N, j0, rng, Mmin=q * delta)
    if w is None:
        return None
    return w[0], w[1], "delta-block"

def gen_step6(rng):
    # delta = r*u with exactly 13 multiples, cofactor block with as few numbers coprime to 30 / 210 / 2310 as possible
    r = rng.choice([7, 11, 13])
    u = rng.randint(1, 30) if rng.random() < 0.8 else rng.randint(1, 120)
    delta = r * u
    N = 13
    if r == 13:
        j0 = rng.choice([114, 2184]) + 2310 * rng.randint(0, 10 ** 5)
    elif r == 11:
        j0 = 210 * rng.randint(1, 10 ** 5) - 6 + rng.randint(-1, 1)
    else:
        j0 = 30 * rng.randint(1, 10 ** 5) - 6 + rng.randint(-1, 1)
    w = window_for(delta, N, j0, rng, Mmin=13 * delta)
    if w is None:
        return None
    return w[0], w[1], "step6/4-tight(r=%d)" % r

def gen_two_prog(rng):
    # windows where 11u*13 structure of Step 6 (r=11) or the 11-progression of Step 4 is present: M in [143u,154u)
    u = rng.randint(1, 25)
    M = rng.randint(143 * u, 154 * u - 1)
    s = rng.random()
    if s < 0.5:
        x = 143 * u * 2310 * rng.randint(0, 10 ** 4) + 143 * u * rng.choice([113, 2183, rng.randint(0, 2310)]) + rng.randint(0, 11 * u)
    else:
        x = rng.randint(0, 10 ** 12)
    return M, x, "M in [143u,154u)"

GENS = [gen_random, gen_delta, gen_delta, gen_step6, gen_two_prog]

def worker(args):
    seed, seconds = args
    rng = random.Random(seed)
    t0 = time.time()
    stats = {}
    viol = []
    surplus_hist = {}
    incomplete = 0
    n = 0
    while time.time() - t0 < seconds:
        g = GENS[n % len(GENS)]
        n += 1
        w = g(rng)
        if w is None:
            continue
        M, x, tag = w
        if M < 2 or M > 4000:
            continue
        nb = r6lib.neighbourhoods(M, x, CAP)
        st = stats.setdefault(tag, [0, 0, 0, 0, 0])      # windows, nonempty K, max|K|, unsaturated, with bigprime k
        st[0] += 1
        if not nb:
            continue
        st[1] += 1
        st[2] = max(st[2], len(nb))
        if any(k % q == 0 for k in nb for q in BIG):
            st[4] += 1
        match, owner = r6lib.max_matching(nb)
        if len(match) < len(nb):
            st[3] += 1
            v = r6lib.small_violator(nb, CAP)
            if v is not None:
                viol.append((M, x, v))
        if n % 40 == 0 and len(nb) <= 400:
            s, complete = min_surplus(nb)
            if not complete:
                incomplete += 1
            key = (tag, s)
            surplus_hist[key] = surplus_hist.get(key, 0) + 1
            if s < 0:
                viol.append((M, x, "surplus<0"))
    return stats, viol, surplus_hist, incomplete

def main():
    seed = int(sys.argv[1])
    seconds = float(sys.argv[2])
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 18
    t0 = time.time()
    with Pool(nproc) as pool:
        res = pool.map(worker, [(seed * 1000 + i, seconds) for i in range(nproc)])
    tot = {}
    viol = []
    hist = {}
    inc = 0
    for stats, v, sh, ic in res:
        for tag, st in stats.items():
            t = tot.setdefault(tag, [0, 0, 0, 0, 0])
            t[0] += st[0]; t[1] += st[1]; t[2] = max(t[2], st[2]); t[3] += st[3]; t[4] += st[4]
        viol.extend(v)
        inc += ic
        for k, c in sh.items():
            hist[k] = hist.get(k, 0) + c
    print("seed", seed, "seconds", seconds, "nproc", nproc)
    for tag in sorted(tot):
        t = tot[tag]
        print("  %-22s windows=%d  K nonempty=%d  K contains multiple of 13/17/19/23=%d  max|K|=%d  K not matchable=%d"
              % (tag, t[0], t[1], t[4], t[2], t[3]))
    print("  total windows:", sum(t[0] for t in tot.values()))
    print("  VIOLATORS (|N(X)|<|X|, |N(X)|<=23):", len(viol))
    for v in viol[:10]:
        print("     ", v)
    print("  exact min-surplus on subsample (tag, surplus): count ; searches hitting the state limit:", inc)
    for k in sorted(hist):
        print("     ", k, hist[k])
    print("time %.1f" % (time.time() - t0))

if __name__ == "__main__":
    main()
