"""Negative control / search-power control on the SAME window model and offset machinery.

False statement (Section 9.9 of the note: "hosts with exactly the source's smooth part fails
from p = 7 on"):   Z_p(J) >= Phi_p(L) - 1   for every window J of length L,
Z_p(J) = number of p-rough elements of J.  The search minimises Z_p(J) over offsets by coordinate
descent + kicks.  Its extreme case is known exactly: a window of length j(P#) - 1 with no element
coprime to P# exists (j = Jacobsthal's function, P = largest prime below p), and none of length j(P#).
Known values j(P#) (OEIS A048670): P = 2,3,5,7,11,13,17,19,23,29,31,37,41,43,47:
2,4,6,10,14,22,26,34,40,46,58,66,74,90,100.

  python control_jacobsthal.py SECONDS_PER_CASE
"""
import random
import sys
import time

import numpy as np

import mlib

JAC = {2: 2, 3: 4, 5: 6, 7: 10, 11: 14, 13: 22, 17: 26, 19: 34, 23: 40, 29: 46, 31: 58, 37: 66, 41: 74, 43: 90,
       47: 100}


def minZ(p, L, secs, rng):
    w = mlib.Window(p, L, mlib.random_offsets(p, L, rng))
    best = (L + 1, None)
    t0 = time.time()
    while time.time() - t0 < secs:
        for j, a in enumerate(mlib.random_offsets(p, L, rng)):
            w.set_offset(j, a)
        cur = int((w.V.sum(axis=1) == 0).sum())
        stall = 0
        while stall < 30 and time.time() - t0 < secs:
            improved = False
            order = list(range(w.nq))
            rng.shuffle(order)
            for j in order:
                q = w.qs[j]
                other = np.delete(w.V, j, axis=1)
                rr = (other.sum(axis=1) == 0)
                R = int(rr.sum())
                C = np.bincount(w.pos[rr] % q, minlength=q)
                cands = np.arange(w.nc[j])
                Z = R - C[cands % q]
                b = Z.min()
                if b < cur:
                    improved = True
                ties = np.nonzero(Z == b)[0]
                w.set_offset(j, int(ties[rng.randrange(len(ties))]))
                cur = int(b)
            if cur < best[0]:
                best = (cur, list(w.a))
            if best[0] == 0:
                return best
            if not improved:
                stall += 1
                for j in rng.sample(range(w.nq), min(w.nq, rng.choice([1, 2, 3]))):
                    w.set_offset(j, rng.randrange(w.nc[j]))
                cur = int((w.V.sum(axis=1) == 0).sum())
    return best


def main():
    secs = float(sys.argv[1])
    rng = random.Random(11)
    print('P   p   L=j(P#)-1  Phi_p(L)-1   min Z found  (exact 0 exists)   |  L=j(P#): min Z found (exact >= 1)')
    for P in [7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]:
        p = mlib.next_prime(P)
        j = JAC[P]
        L = j - 1
        sd = mlib.SourceData(p, L)
        z0, offs = minZ(p, L, secs, rng)
        # verify on the actual integers
        ver = ''
        if offs is not None:
            x = mlib.construct_x(p, L, offs)
            act = mlib.actual_window_smooth_parts(p, L, x)
            za = sum(1 for m in act if m == 1)
            ver = 'verified on x (%d digits): Z=%d' % (len(str(x)), za)
        z1, _ = minZ(p, L + 1, secs, rng)
        print('%2d %3d %4d %8d %10d   %s   |  %d' % (P, p, L, int(sd.Phi[L]) - 1, z0, ver, z1), flush=True)


if __name__ == '__main__':
    main()
