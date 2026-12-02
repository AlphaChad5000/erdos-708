"""Problem #855 test: what does T5 (Lemma 9.24 with H = all primes < p) give for primes in short intervals?

T5: every window J of y consecutive positive integers has
    #{p-rough elements of J} <= Phi(y, p) + Psi(y, p-1) - 1,
where Phi(y,p) = #{u <= y : all prime factors >= p} (1 included), Psi(y,p-1) = #{u <= y : all prime factors < p}
(1 included). For x >= p every prime in (x, x+y] is p-rough, so
    pi(x+y) - pi(x) <= B(y) := min_p [Phi(y,p) + Psi(y,p-1) - 1].
Compare with pi(y) (the conjecture of #855) and Montgomery-Vaughan 2y/log y.
Usage: python -I t5_problem855.py y1 y2 ...
"""
import sys, math
import numpy as np


def tables(y):
    lpf = np.zeros(y + 1, dtype=np.int64); gpf = np.ones(y + 1, dtype=np.int64)
    for i in range(2, y + 1):
        if lpf[i] == 0:
            lpf[i::i] = np.where(lpf[i::i] == 0, i, lpf[i::i]); gpf[i::i] = i
    return lpf, gpf


if __name__ == "__main__":
    for a in sys.argv[1:]:
        y = int(a)
        lpf, gpf = tables(y)
        lp = lpf[2:]; gp = gpf[2:]
        primes = [p for p in range(2, y + 1) if lpf[p] == p]
        best = None
        for p in primes:
            phi = 1 + int(np.count_nonzero(lp >= p))
            psi = 1 + int(np.count_nonzero(gp < p))
            b = phi + psi - 1
            if best is None or b < best[0]:
                best = (b, p, phi, psi)
        piy = len(primes)
        print(f"y={y}: pi(y)={piy}, 2y/log y={2*y/math.log(y):.0f}, T5 best bound={best[0]} at p={best[1]} "
              f"(Phi={best[2]}, Psi={best[3]}), ratio bound/pi(y)={best[0]/piy:.2f}")
