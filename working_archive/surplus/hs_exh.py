"""hs_exh.py -- (HS) at every window position, small cases.
(HS): #{b in J : m_p(b) > X} >= #{u <= L : u not p-smooth, m_p(u) > X}.
For each (p, L, X): slack = min over all windows J of length L of the left side, minus the right side;
also the same minimum over 'centred' windows only (those containing a multiple of the full period).
Usage: python hs_exh.py p LMAX"""
import sys, numpy as np
p = int(sys.argv[1]); LMAX = int(sys.argv[2])
PR = [q for q in range(2, p) if all(q % d for d in range(2, int(q ** .5) + 1))]
tight = 0; total = 0; notcentred = 0; minslack = None; examples = []
for L in range(p, LMAX + 1):
    per = 1
    for r in PR:
        k = 1
        while r ** k <= L: k += 1
        per *= r ** k                     # r^k > L : enough for thresholds X < L
    n = np.arange(1, per + L + 1, dtype=np.int64)
    m = np.ones(per + L, dtype=np.int64); rest = n.copy()
    for r in PR:
        for _ in range(64):
            d = rest % r == 0
            if not d.any(): break
            rest[d] //= r; m[d] *= r
    mu = m[:L]; nonsm = rest[:L] > 1       # u = 1..L
    Xs = sorted(set(int(v) for v in mu[nonsm]))      # thresholds just below each smooth part that occurs among sources
    for Xv in [0] + Xs:
        X = Xv - 0.5 if Xv else 0.5        # up-set {m > X}; X between consecutive values
        if Xv: X = Xv - 0.5
        rhs = int((nonsm & (mu > X)).sum())
        if rhs == 0: continue
        ind = (m > X).astype(np.int32); cs = np.concatenate([[0], np.cumsum(ind)])
        cnt = cs[L:L + per] - cs[:per]     # window (x, x+L], x = 0..per-1  (integers x+1..x+L are n[x..x+L-1])
        mn = int(cnt.min()); cen = int(cnt[per - L:per].min()) if per > L else mn
        cen = min(cen, int(cnt[0]))
        total += 1
        sl = mn - rhs
        if minslack is None or sl < minslack[0]: minslack = (sl, L, X, mn, rhs)
        if sl == 0: tight += 1
        if cen != mn:
            notcentred += 1
            if len(examples) < 6: examples.append((L, X, mn, cen, rhs, int(cnt.argmin())))
        assert sl >= 0, ("VIOLATION", p, L, X, mn, rhs)
print("p=%d L<=%d: %d cases (L, X); (HS) holds in all; smallest slack %s; slack 0 in %d cases" % (p, LMAX, total, minslack, tight))
print("   cases where no centred window attains the minimum: %d ; examples (L, X, min, centred min, rhs, argmin x): %s" % (notcentred, examples))
