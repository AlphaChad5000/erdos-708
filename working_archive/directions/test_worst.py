"""worst_loss against a direct O(G^2) search on a small synthetic example, and on an example with
huge negative values at small t (the case that broke the running-total version)."""
import numpy as np
from dirlib import worst_loss


def brute(S, H, tg, ztmax, ns):
    best = 0.0
    for n in ns:
        f = (np.minimum(S[:-1], n) - H[:-1]) * np.diff(tg)
        for g1 in range(len(f)):
            s = 0.0
            for g in range(g1, len(f)):
                s += f[g]
                t2 = tg[g + 1]
                if t2 >= ztmax and s > 0:
                    best = max(best, s / t2 / n)
    return best


rng = np.random.default_rng(3)
for scale in (1.0, 1e40):
    G = 60
    tg = np.linspace(0, 10, G)
    S = np.sort(rng.uniform(1e3, 1e5, G))[::-1]
    H = S * (1 + rng.normal(0, 0.05, G))
    H[: G // 3] *= scale  # huge host counts at small t
    S[: G // 3] *= scale
    wl = worst_loss(S, H, tg, 1.0, nmin=1.0, nn=30)
    ns = np.unique(np.concatenate([np.geomspace(max(1.0, S[S > 0].min()), S.max(), 30), S[S > 0][::max(1, (S > 0).sum() // 200)]]))
    b = brute(S, H, tg, 1.0, ns)
    print("scale %g: worst_loss %.6e  brute %.6e  rel diff %.2e" % (scale, wl["loss_n"], b, abs(wl["loss_n"] - b) / max(b, 1e-300)))
