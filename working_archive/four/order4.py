"""order4.py -- does the four-factor certificate depend on how primes of the same 'class' are ordered?
Complete light graph on the set C of all primes below p (every pair of light primes has total weight > theta, no
heavy prime).  The up-set is {Omega_C >= 2} whatever the weights are, so (H4) is the same statement for every such
weight; but the certificate orders the primes by decreasing weight, and any order can be forced by a tiny
perturbation of equal weights.  Compare:  order = increasing size   against   order = decreasing size.
Usage: python order4.py"""
import sys
from slack4 import SieveU
from weak import primes_upto
sys.setrecursionlimit(100000)
def cert_complete(order, L):
    sieves = {}; tot = 0
    for k in range(len(order)):                      # r2 = order[k] is the later prime of the core, Q = order[:k]
        if k not in sieves: sieves[k] = SieveU(sorted(order[:k]))
        s = sieves[k]
        for i in range(k + 1):
            l = L // (order[i] * order[k])
            if l >= 1: tot += max(0, s.z0(l, k) - k - s.lam(l, k))
    return tot
def sources(p, L):
    small = primes_upto(p - 1); n = 0
    for u in range(p, L + 1):
        m = u; om = 0
        for r in small:
            while m % r == 0: m //= r; om += 1
            if om > 2: break
        if m > 1 and om == 2: n += 1
    return n
print("   p        L   sources   CERT(increasing)   CERT(decreasing)")
for p in (7, 11, 13, 19, 29, 43, 61):
    C = primes_upto(p - 1)
    for e in (1.6, 2.0, 2.5, 3.0, 3.5):
        L = min(int(p ** e), 300000)
        src = sources(p, L)
        if src == 0: continue
        up = cert_complete(C, L); down = cert_complete(C[::-1], L)
        print("%4d %8d %9d %18d %18d %s" % (p, L, src, up, down, "" if down >= src else "  <-- decreasing order FAILS"), flush=True)
