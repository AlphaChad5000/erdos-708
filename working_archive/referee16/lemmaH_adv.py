"""Lemma H, adversarial windows for sets H with a large product (no periodic exhaustion possible).

A window J of length L is described by offsets o_q in [0, q): the multiples of q in J are at the
positions o_q, o_q + q, ... (positions 0..L-1). Every tuple of offsets occurs for some x >= 0 (CRT),
so min over windows of #{c in J : H-div} = min over offset tuples of |union of the progressions|.
We minimise this by coordinate descent (for one q at a time, the best offset given the others is
computed exactly), from random starts and from the 'aligned' start (all offsets 0, i.e. J = [1,L]).
Compare with RHS(L) = #{u <= L : H-div, P+(u) >= p}, p = next prime after max H.
usage: python lemmaH_adv.py SEED BUDGET_SECONDS
"""
import sys, time
import numpy as np
from common16 import primes_upto, next_prime, Pplus_array_fast

SEED = int(sys.argv[1])
BUDGET = float(sys.argv[2])
rng = np.random.default_rng(SEED)
LOG = open(f"lemmaH_adv_{SEED}.log", "w")


def log(*a):
    s = " ".join(str(v) for v in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


LMAX = 60000
PP = Pplus_array_fast(LMAX + 5, None)
allp = primes_upto(LMAX)


def descent(H, L, offs, passes=6):
    cnt = np.zeros(L, dtype=np.int32)
    for q, o in zip(H, offs):
        cnt[o::q] += 1
    best = int((cnt > 0).sum())
    for _ in range(passes):
        improved = False
        order = rng.permutation(len(H))
        for idx in order:
            q = H[idx]
            o = offs[idx]
            cnt[o::q] -= 1
            free = (cnt == 0).astype(np.int32)
            pad = (-L) % q
            f = np.concatenate((free, np.zeros(pad, dtype=np.int32))).reshape(-1, q)
            newcov = f.sum(axis=0)  # newly covered positions for each offset
            o2 = int(np.argmin(newcov))
            if newcov[o2] < newcov[o]:
                improved = True
                offs[idx] = o2
            else:
                o2 = o
            cnt[o2::q] += 1
        cur = int((cnt > 0).sum())
        best = min(best, cur)
        if not improved:
            break
    return int((cnt > 0).sum()), offs


t0 = time.time()
n_inst = 0
fails = 0
best_ratio = (0.0, None)
min_slack = (10 ** 9, None)
best_used = (0.0, None)
while time.time() - t0 < BUDGET:
    typ = rng.integers(0, 4)
    if typ == 0:  # all primes below p
        p = int(rng.choice([q for q in allp if 5 <= q <= 300]))
        H = [q for q in allp if q < p]
    elif typ == 1:  # band
        lo = int(rng.integers(1, 60))
        hi = lo + int(rng.integers(5, 250))
        H = [q for q in allp if lo < q <= hi]
    elif typ == 2:  # random subset
        pool = [q for q in allp if q < int(rng.choice([50, 100, 300]))]
        k = int(rng.integers(2, min(40, len(pool)) + 1))
        H = sorted(int(v) for v in rng.choice(pool, size=k, replace=False))
    else:  # odd primes / primes without 2,3
        p = int(rng.choice([q for q in allp if 11 <= q <= 300]))
        H = [q for q in allp if 3 < q < p] if rng.random() < 0.5 else [q for q in allp if 2 < q < p]
    if not H:
        continue
    p = next_prime(H[-1])
    L = int(rng.choice([rng.integers(p, 4 * p + 1), rng.integers(p, p * p + 1), rng.integers(2, 3000),
                        rng.integers(3000, LMAX)]))
    L = max(1, min(L, LMAX))
    u = np.arange(1, L + 1)
    hd = np.zeros(L, dtype=bool)
    for q in H:
        hd |= (u % q == 0)
    rhs = int((hd & (PP[1:L + 1] >= p)).sum())
    best = int(hd.sum())  # aligned window [1, L]
    restarts = 3 if L > 20000 else 8
    for r in range(restarts):
        offs = [int(rng.integers(0, q)) for q in H] if r > 0 else [q - 1 for q in H]
        val, offs = descent(H, L, offs)
        best = min(best, val)
    n_inst += 1
    sl = best - rhs
    if sl < 0:
        fails += 1
        log("FAIL", H[:5], len(H), "L", L, "best", best, "rhs", rhs)
    if rhs > 0 and rhs / best > best_ratio[0]:
        best_ratio = (rhs / best, (f"{len(H)} primes {H[0]}..{H[-1]}", L, best, rhs))
    s_allow = int(hd.sum()) - rhs
    deficit = int(hd.sum()) - best
    if rhs > 0 and s_allow > 0 and deficit / s_allow > best_used[0]:
        best_used = (deficit / s_allow, (f"{len(H)} primes {H[0]}..{H[-1]}", L, best, rhs, deficit, s_allow))
    if rhs > 0 and sl < min_slack[0]:
        min_slack = (sl, (f"{len(H)} primes {H[0]}..{H[-1]}", L, best, rhs))
log(f"instances {n_inst}, failures {fails}")
log(f"largest RHS / (min found) {best_ratio}")
log(f"smallest slack with RHS>0 {min_slack}")
log(f"largest deficit/s among instances with RHS > 0 (fraction of the allowance #{{u<=L: H-div, P+(u)<p}} used; Lemma H <=> <= 1): {best_used}")
log(f"time {time.time() - t0:.0f}s")
LOG.close()
