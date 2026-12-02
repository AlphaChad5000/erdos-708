"""One Hall condition of Statement (M), on windows built to break it.

For the up-set U = {p-smooth m > 1}, Hall's condition for (M) reads
    F_J <= F_L + Psi
with F_J = #{b in J : no prime factor < p}, F_L = the same for J = [1, L],
Psi = #{u in [2, L] : every prime factor < p}.
(The same instance is the threshold set {w > 1/2} for weight 1 on every prime < p,
so it is also needed by the weaker dominance form (M_w).)

Windows: x is chosen residue by residue (CRT) to keep as many survivors as possible:
greedy over the primes q < p in increasing order, each time removing the residue class
with the fewest survivors, followed by a few rounds of local improvement.

  python sieve_hall.py L1,L2,... [rounds]
"""
from __future__ import annotations

import sys

import numpy as np


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i :: i] = False
    return np.nonzero(s)[0]


def spf_lpf(n):
    spf = np.zeros(n + 1, dtype=np.int64)
    lpf = np.ones(n + 1, dtype=np.int64)
    for q in primes_upto(n):
        q = int(q)
        idx = np.arange(q, n + 1, q)
        unset = spf[idx] == 0
        spf[idx[unset]] = q
        lpf[idx] = q  # increasing q, so the last write is the largest prime factor
    return spf, lpf


def greedy_window(L, qs, rounds):
    """Residue r_q (positions i in 1..L with i = r_q mod q are removed) for each q."""
    pos = np.arange(1, L + 1, dtype=np.int64)
    res = {}
    alive = np.ones(L, dtype=bool)
    for q in qs:
        q = int(q)
        cnt = np.bincount(pos[alive] % q, minlength=q)
        r = int(np.argmin(cnt))
        res[q] = r
        alive &= (pos % q) != r
    # local improvement: re-choose each residue given the others
    for _ in range(rounds):
        changed = False
        for q in qs:
            q = int(q)
            # survivors of all other primes
            mask = np.ones(L, dtype=bool)
            for q2, r2 in res.items():
                if q2 != q:
                    mask &= (pos % q2) != r2
            cnt = np.bincount(pos[mask] % q, minlength=q)
            r = int(np.argmin(cnt))
            if cnt[r] < cnt[res[q]]:
                res[q] = r
                changed = True
        if not changed:
            break
    mask = np.ones(L, dtype=bool)
    for q, r in res.items():
        mask &= (pos % q) != r
    return int(mask.sum())


def main():
    Ls = [int(t) for t in sys.argv[1].split(",")]
    rounds = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    worst_overall = None
    for L in Ls:
        spf, lpf = spf_lpf(L)
        allq = primes_upto(L)
        u = np.arange(L + 1)
        worst = None
        # p from 3 up to L; sample the primes so long runs stay manageable
        ps = [int(p) for p in allq if p >= 3]
        if len(ps) > 120:
            step = len(ps) / 120.0
            ps = sorted(set(ps[int(i * step)] for i in range(120)) | set(ps[:40]))
        for p in ps:
            F_L = 1 + int(np.count_nonzero(spf[2:] >= p))
            Psi = int(np.count_nonzero(lpf[2:] < p))
            qs = allq[allq < p]
            F_J = greedy_window(L, qs, rounds if len(qs) <= 300 else 0)
            slack = F_L + Psi - F_J
            if worst is None or slack < worst[0]:
                worst = (slack, p, F_J, F_L, Psi)
            if slack < 0:
                print("VIOLATION L=%d p=%d F_J=%d F_L=%d Psi=%d" % (L, p, F_J, F_L, Psi), flush=True)
        print("L=%d: smallest slack %d at p=%d (F_J=%d, F_L=%d, Psi=%d)" % ((L,) + worst), flush=True)
        if worst_overall is None or worst[0] < worst_overall[0]:
            worst_overall = (worst[0], L) + worst[1:]
    print("overall smallest slack %d at L=%d p=%d" % worst_overall[:3])


if __name__ == "__main__":
    main()
