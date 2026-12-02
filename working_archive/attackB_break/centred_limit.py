"""Where are centred windows heading as L -> infinity (p fixed)?  A heuristic limit, not a proof.

For the centred window N + [-a, a'] (a ~ a' ~ L/2) and the up-set {m > X}, X = L/t,
   E(X) = sum_{m <= X, m p-smooth} [Phi(a/m) + Phi(a'/m) - Phi(L/m)],   A(X) = Psi(L) - Psi(X)
(see centred_big.py).  For p fixed and L -> infinity the p-smooth numbers in a bounded range of
log-scale become uniformly distributed in log m (their local log-density is ~ c (log L)^(k-1) on
both sides), so
   E/A  ->  J(p, t) / log t,   J(p, t) = int_t^infinity g(y) dy/y,   g(y) = 2 Phi(floor(y/2)) - Phi(floor(y)),
and the partial integral J_Y = sum_{t <= n < Y} g(n) log(1 + 1/n) shows how the limit builds up
with the scale y = L/m.  At finite L the log-density is tilted towards small y by a factor of about
y^(-(k-1)/log L) (k = number of primes below p), which is why the finite-L values lag behind.

  python centred_limit.py p1,p2,... t_over_p1,t_over_p2,... YMAX
"""
import sys

import numpy as np

import mlib


def main():
    ps = [int(v) for v in sys.argv[1].split(',')]
    tf = [float(v) for v in sys.argv[2].split(',')]
    Ymax = int(float(sys.argv[3]))
    checkpoints = [10 ** e for e in range(3, 12) if 10 ** e <= Ymax]
    for p in ps:
        qs = mlib.primes_below(p)
        free = np.ones(Ymax + 1, dtype=bool)
        free[0] = False
        for q in qs:
            free[q::q] = False
        Phi = np.cumsum(free).astype(np.int64)
        n = np.arange(Ymax, dtype=np.int64)
        g = 2 * Phi[n // 2] - Phi[n]
        w = np.zeros(Ymax)
        w[1:] = np.log1p(1.0 / n[1:])
        gw = g * w
        cum = np.cumsum(gw)
        for f in tf:
            t = int(round(f * p))
            out = []
            for Y in checkpoints:
                if Y <= t:
                    continue
                J = cum[Y - 1] - cum[t - 1]
                out.append('Y=1e%d: %.3f' % (int(np.log10(Y)), J / np.log(t)))
            print('p=%d t=%d (t/p=%g): J_Y/log t   %s' % (p, t, f, '  '.join(out)), flush=True)


if __name__ == '__main__':
    main()
