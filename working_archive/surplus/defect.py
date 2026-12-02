"""defect.py  --  exact worst-case tables for the 'carry the surplus' attempt at (M).

For a set S of primes below p, N = prod(S):
  Phi_S(l)   = #{1 <= t <= l : t free of S}
  Zmin_S(l)  = least number of S-free integers among l consecutive integers
  d_S(l)     = Phi_S(l) - Zmin_S(l)   (periodic in l with period N, d_S(0)=0)
Piece value (window-free lower bound for a piece n*C_T, T = primes<p not in S):
  F_S(l) = A_T(l) - d_S(l mod N),  A_T(l) = #{t <= l : all prime factors in T}
Usage: python defect.py p s1,s2,...   -> saves d_<p>_<S>.npy
"""
import sys, numpy as np
from multiprocessing import Pool

def free_mask(S, N):
    m = np.ones(N, dtype=bool)
    for r in S:
        m[::r] = False          # index j <-> integer j (mod N); j=0 is divisible by all
    return m

_cs = None
def _init(S, N):
    global _cs
    m = free_mask(S, N)
    mm = np.concatenate([m, m]).astype(np.int32)
    _cs = np.concatenate([[0], np.cumsum(mm)]).astype(np.int32)   # cs[i] = # free in [0,i)

def _work(args):
    lo, hi, N = args
    out = np.empty(hi - lo, dtype=np.int32)
    cs = _cs
    for l in range(lo, hi):
        out[l - lo] = (cs[l:l + N] - cs[:N]).min()   # windows [s, s+l), s = 0..N-1
    return lo, out

def defect(S, nproc=16):
    N = 1
    for r in S: N *= r
    m = free_mask(S, N)
    phi = np.concatenate([[0], np.cumsum(m[1:].astype(np.int32))]).astype(np.int32)  # phi[l] = # free in [1,l], l<N
    step = max(1, N // (nproc * 8))
    tasks = [(lo, min(N, lo + step), N) for lo in range(0, N, step)]
    zmin = np.empty(N, dtype=np.int32)
    with Pool(nproc, initializer=_init, initargs=(S, N)) as pool:
        for lo, out in pool.imap_unordered(_work, tasks):
            zmin[lo:lo + len(out)] = out
    return N, phi - zmin, zmin

if __name__ == "__main__":
    p = int(sys.argv[1]); S = [int(x) for x in sys.argv[2].split(",")]
    N, d, zmin = defect(S)
    name = "d_%d_%s.npy" % (p, "_".join(map(str, S)))
    np.save(name, d)
    print(name, "N=%d" % N, "max defect=%d" % d.max(), "at l=%d" % int(d.argmax()))
