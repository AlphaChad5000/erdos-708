"""centred.py -- the half-space instance of (M) on windows centred at a common multiple, at very large L (exact).
Window: N + [-a, a'] with a + a' + 1 = L and N divisible by everything; the element N + d has p-smooth part m_p(|d|).
Up-set {m > X}.  D = #{b in J : m_p(b) > X} - #{u <= L : u not p-smooth, m_p(u) > X}
                  = h(L) - h(a) - h(a') + #{p-smooth u in (X, L]},   h(y) = #{d <= y : m_p(d) <= X} = sum_{m <= X smooth} Phi_p(y/m).
(M) says D >= 0.  Usage: python centred.py p"""
import sys, bisect, random, numpy as np
from itertools import combinations
p = int(sys.argv[1]) if len(sys.argv) > 1 else 19
PR = [q for q in range(2, p) if all(q % d for d in range(2, int(q ** .5) + 1))]
divs = [(1, 1)]
for r in PR: divs += [(d * r, -s) for d, s in divs]
dv = np.array([d for d, s in divs], dtype=np.int64); sg = np.array([s for d, s in divs], dtype=np.int64)
def Phi(y):                       # y: int64 array ; exact Legendre
    out = np.zeros(len(y), dtype=np.int64)
    for d, s in zip(dv, sg): out += s * (y // d)
    return out
def smooth(lim):
    xs = [1]
    for r in PR:
        new = []
        for x in xs:
            y = x
            while y <= lim: new.append(y); y *= r
        xs = new
    return np.array(sorted(xs), dtype=np.int64)
rnd = random.Random(1)
worst = None
for e in range(4, 18):
    for mult in (1, 3):
        L = mult * 10 ** e
        sm = smooth(L)
        row = []
        for c in (p, p + 4, 30, 50, 80, 120, 200, 300, 400, 600, 900, 1500, 3000, 10000, 10 ** 6):
            X = L // c
            if X < 1: continue
            ms = sm[:bisect.bisect_right(sm, X)]
            allow = len(sm) - len(ms)
            hL = int(Phi(L // ms).sum())
            best = None
            for a in [(L - 1) // 2, (L - 1) // 3, (L - 1) // 4, (L - 1) // 7] + [rnd.randrange(1, L - 1) for _ in range(6)]:
                a2 = L - 1 - a
                D = hL - int(Phi(a // ms).sum()) - int(Phi(a2 // ms).sum()) + allow
                if best is None or D < best[0]: best = (D, a)
            ratio = best[0] / allow if allow else float("inf")
            row.append((c, best[0], allow, round(ratio, 3)))
            if allow and (worst is None or ratio < worst[0]): worst = (ratio, L, c, best)
            if best[0] < 0: print("VIOLATION p=%d L=%d c=%d a=%d D=%d" % (p, L, c, best[1], best[0]), flush=True)
        r = min(row, key=lambda t: t[3])
        print("p=%d L=%.0e  smooth<=L %d   worst over c: c=%d  D=%d  allowance=%d  D/allowance=%.3f" % (p, L, len(sm), r[0], r[1], r[2], r[3]), flush=True)
print("overall smallest D/allowance:", worst)
