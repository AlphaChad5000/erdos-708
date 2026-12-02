"""Helpers for the tests of Proposition T (written from the definitions in paper_under_review.md).

Entries: for every n <= N and every prime power q^e | n (e >= 1) one entry (n, q, e), sorted by n,
then q, then e. So the entries of n list its prime factors r_1 <= r_2 <= ... with multiplicity,
and e is "the j-th copy of q" in the notation of [C2].
"""
import numpy as np
from common16 import primes_upto


def ell(s, z):
    return np.maximum(s + z - 1.0, 0.0) - np.maximum(s - 1.0, 0.0)


class Entries:
    def __init__(self, N):
        self.N = N
        ps = primes_upto(N)
        self.primes = np.array(ps, dtype=np.int64)
        ns, qs, es = [], [], []
        for q in ps:
            qe = q
            e = 1
            while qe <= N:
                m = np.arange(qe, N + 1, qe, dtype=np.int64)
                ns.append(m)
                qs.append(np.full(m.size, q, dtype=np.int64))
                es.append(np.full(m.size, e, dtype=np.int64))
                qe *= q
                e += 1
        n = np.concatenate(ns)
        q = np.concatenate(qs)
        e = np.concatenate(es)
        order = np.lexsort((e, q, n))
        self.n = n[order].astype(np.int64)
        self.q = q[order].astype(np.int64)
        self.e = e[order].astype(np.int64)
        # start[n] = first entry index of n ; start[N+1] = len
        self.start = np.searchsorted(self.n, np.arange(N + 2), side="left")
        self.Omega = np.diff(self.start)[: N + 1]  # Omega[n] for n = 0..N
        # Omega = 3 numbers up to N with r1 <= r2 <= r3
        k3 = np.nonzero(self.Omega == 3)[0]
        st = self.start[k3]
        self.k3 = k3
        self.r1 = self.q[st]
        self.r2 = self.q[st + 1]
        self.r3 = self.q[st + 2]

    def w_all(self, zarr, upto=None):
        """w(b) for b = 0..upto (zarr indexed by prime value)."""
        if upto is None:
            upto = self.N
        s1 = self.start[upto + 1]
        return np.bincount(self.n[:s1], weights=zarr[self.q[:s1]], minlength=upto + 1)[: upto + 1]

    def c2_terms(self, x, M, zarr):
        """[C2] decomposition over I = {x+1..x+M}: per entry the term ell(sigma_{i-1}, z_{r_i}).
        returns (q, e, term) arrays for the entries of the window and the direct sum of (w(b)-1)^+."""
        s0 = self.start[x + 1]
        s1 = self.start[x + M + 1]
        qq = self.q[s0:s1]
        ee = self.e[s0:s1]
        nn = self.n[s0:s1]
        z = zarr[qq]
        cs = np.cumsum(z)
        excl = cs - z
        first = self.start[nn] - s0
        sigma = excl - excl[first]
        term = ell(sigma, z)
        w = np.bincount(nn - (x + 1), weights=z, minlength=M)
        direct = np.maximum(w - 1.0, 0.0).sum()
        return qq, ee, term, sigma, direct

    def lhs_parts(self, M, zarr):
        """for the Omega=3 numbers k <= M: sum (w-2)^+, sum ell(z_r1, z_r2), and per p: A_p, B_p,
        counts #caseA_p (r1=r2=p) and the source lists."""
        m = self.k3 <= M
        r1, r2, r3 = self.r1[m], self.r2[m], self.r3[m]
        z1, z2, z3 = zarr[r1], zarr[r2], zarr[r3]
        wk = z1 + z2 + z3
        excess = np.maximum(wk - 2.0, 0.0).sum()
        lt = ell(z1, z2)
        A = r1 == r2
        B = ~A
        Ap = np.bincount(r2[A], weights=lt[A], minlength=M + 1)
        Bp = np.bincount(r2[B], weights=lt[B], minlength=M + 1)
        nA = np.bincount(r2[A], minlength=M + 1)
        return excess, lt.sum(), Ap, Bp, nA, (r1, r2, r3, z1, z2, z3, wk, lt)


def offsets_window(M, zdict, offs, Ecap):
    """Weights on a window described by offsets (adversarial windows of arbitrary position).
    zdict: {q: z_q}; offs: {q: o_q in [0, q^Ecap[q])}; position t in [0, M) has
    v_q = #{1 <= e <= Ecap[q] : t == o_q mod q^e}. Returns w over the window (length M)."""
    w = np.zeros(M)
    for q, zq in zdict.items():
        if zq == 0:
            continue
        o = offs[q]
        qe = q
        for e in range(1, Ecap[q] + 1):
            st = o % qe
            if st < M:
                w[st::qe] += zq
            qe *= q
    return w
