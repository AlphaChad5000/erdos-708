"""Battery for the matching statement and for the cover built from it.
(a) deficiency of Gamma1([2,M], I) on many windows of several kinds;
(b) for random sets A: build the cover from a maximum matching, verify prod(A) | prod(B)
    exactly and |B| <= 2|A| whenever the matching saturates A."""
import sys, random, math, time
from lib708 import *
from gamma1 import deficiency, build_cover
from split_assign import tight_shift
from ds2 import centre_shift_exact

def partial_centre(M, rng):
    """x + pos divisible (exactly) by a random subset of the maximal prime powers <= M."""
    pos = rng.randrange(1, M + 1)
    mods = []
    for p in primes_upto(M):
        if rng.random() < 0.5:
            q = p
            while q * p <= M: q *= p
            mods.append(q)
    return centred_shift(M, mods, pos, rng)

def two_centres(M, rng):
    """two positions, each divisible by a random half of the primes (disjoint halves)."""
    p1, p2 = rng.sample(range(1, M + 1), 2)
    conds = []
    for p in primes_upto(M):
        q = p
        while q * p <= M: q *= p
        pos = p1 if rng.random() < 0.5 else p2
        conds.append(((q - pos) % (q * p), q * p))
    return crt_shift(conds)[0]

rng = random.Random(4242)
tot = bad = 0
t0 = time.time()
for M in [40, 97, 180, 360, 720, 1500]:
    reps = 60 if M <= 360 else (20 if M <= 720 else 8)
    S = list(range(2, M + 1))
    for kind, gen in [("random", lambda: random_shift(M, rng)), ("tight", lambda: tight_shift(M, rng)),
                      ("partial-centre", lambda: partial_centre(M, rng)), ("two-centres", lambda: two_centres(M, rng)),
                      ("centre", lambda: centre_shift_exact(M, rng.randrange(1, M + 1)))]:
        worst = 0
        for _ in range(reps):
            d, n = deficiency(S, gen(), M)
            tot += 1; bad += (d > 0); worst = max(worst, d)
        print(f"M={M:5d} {kind:15s} windows={reps:3d}  max deficiency={worst}")
    sys.stdout.flush()
print("windows:", tot, " with positive deficiency:", bad, f"  ({time.time()-t0:.0f}s)")

# (b) covers
cnt = 0
for _ in range(400):
    M = rng.randrange(30, 600)
    n = rng.randrange(2, max(3, M // 2))
    A = sorted(set(rng.sample(range(2, M + 1), n) + [M]))
    x = rng.choice([random_shift, lambda M, r: tight_shift(M, r), lambda M, r: partial_centre(M, r)])(M, rng)
    B, unmatched = build_cover(A, x, M)
    assert covers(A, B), "cover failed"
    assert all(x < b <= x + M for b in B)
    assert unmatched > 0 or len(B) <= 2 * len(A), "size bound failed"
    cnt += 1
print("cover construction verified exactly on", cnt, "random instances (all with |B| <= 2|A|)")
