"""Independent brute-force check of h(k): max number of distinct 3-AP common differences over k-subsets
of {0, ..., N} containing 0 (translation invariance). Lower-bound check only (finite box), used to
cross-validate the exact search in h3ap.py.
Usage: python -I h3ap_brute.py k N
"""
import sys
from itertools import combinations


def h_of(U):
    S = set(U); ds = set()
    L = sorted(U)
    for i, a in enumerate(L):
        for b in L[i + 1:]:
            if 2 * b - a in S:
                ds.add(b - a)
    return len(ds)


if __name__ == "__main__":
    k, N = int(sys.argv[1]), int(sys.argv[2])
    best, arg = -1, None
    for rest in combinations(range(1, N + 1), k - 1):
        U = (0,) + rest
        v = h_of(U)
        if v > best:
            best, arg = v, U
    print(f"k={k} N={N} max distinct 3-AP differences = {best} at {arg}")
