"""Lemma H, Step 2 and the cited [C3], over every window position.

For H sorted, a in H, Q_a = H_{<a}, l_a = floor(L/a):
  Z(J/a; Q_a) = #{c in J : a | c, no prime of Q_a divides c}       (J = {x+1..x+L})
  Step 2 claims  Z(J/a; Q_a) >= z0(l_a; Q_a) - m_a,  m_a = min(z0, n_a + Lambda(l_a; Q_a)).
The count is periodic in x with period prod(H); every x in [0, prod H) is tested, for L = 1..2*prod(H)
(capped at LCAP).
Also: [C3] itself, min over windows K of length l of Z(K; Q) >= z0(l; Q) - |Q| - Lambda(l; Q), for every
initial segment Q of H (periodic mod prod Q), l = 1..2*prod(Q) (capped), as a check on my Lambda.
Also: Step 1 identity  #{c in J: H-div} = sum_a Z(J/a; Q_a)  for every window, and the proof's bound
sum_a (z0 - m_a) <= min_x #{c in J : H-div}.
usage: python lemmaH_step2.py PMAX LCAP
"""
import sys, time, itertools
import numpy as np
from common16 import primes_upto, Segments, make_lambda
from lemmaH_exhaustive import min_window_counts

PMAX = int(sys.argv[1])
LCAP = int(sys.argv[2])
LOG = open(f"lemmaH_step2_{PMAX}.log", "w")


def log(*a):
    s = " ".join(str(v) for v in a)
    print(s, flush=True)
    LOG.write(s + "\n")
    LOG.flush()


t0 = time.time()
cand = [q for q in primes_upto(50)]
sets = []


def rec(start, prod, cur):
    if cur:
        sets.append(tuple(cur))
    for j in range(start, len(cand)):
        if prod * cand[j] > PMAX:
            break
        rec(j + 1, prod * cand[j], cur + [cand[j]])


rec(0, 1, [])
log(f"{len(sets)} sets, PMAX {PMAX}, LCAP {LCAP}")
fails = 0
c3fails = 0
idfails = 0
boundfails = 0
nwin = 0
c3win = 0
tight2 = 0
tightc3 = 0
for H in sets:
    P = int(np.prod(H))
    Lmax = min(2 * P, LCAP)
    seg = Segments(list(H), Lmax + 5)
    Lam = make_lambda(seg)
    N = P + Lmax + 2
    c = np.arange(N + 1)
    total = np.zeros(N + 1, dtype=np.int64)
    sum_mins_bound = np.zeros(Lmax + 1, dtype=np.int64)
    hdiv = np.zeros(N + 1, dtype=np.int64)
    for q in H:
        hdiv[q::q] = 1
    hdiv[0] = 0
    for ia, a in enumerate(H):
        g = (c % a == 0)
        for q in H[:ia]:
            g &= (c % q != 0)
        g = g.astype(np.int64)
        g[0] = 0
        total += g
        mins = min_window_counts(g, P, Lmax)
        for L in range(1, Lmax + 1):
            l = L // a
            z0 = seg.z0(l, ia)
            m = 0 if l == 0 else min(z0, ia + Lam(l, ia))
            b = z0 - m
            sum_mins_bound[L] += b
            if mins[L] < b:
                fails += 1
                if fails < 20:
                    log("STEP2 FAIL", H, a, L, mins[L], b)
            if mins[L] == b and b > 0:
                tight2 += 1
        nwin += P * Lmax
    if not np.array_equal(total, hdiv):
        idfails += 1
        log("STEP1 identity FAIL", H)
    hmins = min_window_counts(hdiv, P, Lmax)
    for L in range(1, Lmax + 1):
        if hmins[L] < sum_mins_bound[L]:
            boundfails += 1
            log("proof bound exceeds true min", H, L)
    # [C3] for initial segments Q = H[:k], k>=1
    for k in range(1, len(H) + 1):
        Q = H[:k]
        PQ = int(np.prod(Q))
        lmax = min(2 * PQ, LCAP, Lmax)
        f = np.ones(PQ + lmax + 2, dtype=np.int64)
        cc = np.arange(PQ + lmax + 2)
        for q in Q:
            f[cc % q == 0] = 0
        f[0] = 0
        mins = min_window_counts(f, PQ, lmax)
        for l in range(1, lmax + 1):
            b = seg.z0(l, k) - k - Lam(l, k)
            if mins[l] < b:
                c3fails += 1
                log("C3 FAIL", Q, l, mins[l], b)
            if mins[l] == b:
                tightc3 += 1
        c3win += PQ * lmax
log(f"Step 2 windows (H, a-summed, L, x): {nwin}, failures {fails}, cases with equality (b>0): {tight2}")
log(f"Step 1 identity failures: {idfails}; proof bound > true min: {boundfails}")
log(f"[C3] windows: {c3win}, failures {c3fails}, equality cases {tightc3}")
log(f"time {time.time() - t0:.1f}s")
LOG.close()
