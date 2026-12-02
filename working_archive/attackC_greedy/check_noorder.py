"""Windows in which no order of the primes (even one chosen after seeing the
window) gives a successful tree greedy, checked on actual integers.

For every prime r < p we exhibit a class n divisible by r whose block with
S = all primes < p except r is negative; that is the block of n in every order
whose last prime is r, so every order fails.  Block (true smooth parts):
   #{j in J/n : j free of S} - #{t <= L//n : t free of S, t not p-smooth}.
Also: (M) holds there (explicit assignment, certify.py) and the exact-first
greedies small / fewfut succeed.

  python check_noorder.py P L X [P L X ...]
"""
import sys
import gm
from treegreedy import Blocks
from certify import assignment


def check(p, L, x):
    P = [q for q in gm.primes_upto(p - 1)]
    inst = gm.Inst(p, L)
    assert inst.primes == P, "not all primes below p are visible; use a larger L"
    w = inst.window(x)
    B = Blocks(w)
    def smooth(t):
        for q in P:
            while t % q == 0:
                t //= q
        return t == 1
    print("p=%d L=%d x=%d" % (p, L, x))
    allbad = True
    for j, r in enumerate(P):
        S = [q for q in P if q != r]
        Sidx = frozenset(i for i in range(len(P)) if i != j)
        cand = [c for c in range(inst.C) if j in B.primes_of[c] and B.value(c, Sidx) < 0]
        if not cand:
            print("  last prime %d: no negative block" % r)
            allbad = False
            continue
        n = inst.ms[max(cand, key=lambda c: -B.value(c, Sidx))]
        Jn = [b // n for b in range((x // n + 1) * n, x + L + 1, n)]
        have = sum(1 for t in Jn if all(t % q for q in S))
        need = sum(1 for t in range(1, L // n + 1) if all(t % q for q in S) and not smooth(t))
        print("  last prime %2d: class n = %d (l = %d): J/n has %d elements free of S, sources need %d -> block %d"
              % (r, n, L // n, have, need, have - need))
        allbad = allbad and have < need
    print("  every order fails:", allbad)
    print("  greedies small/fewfut unserved:", gm.greedy(w, "small")["unserved"], gm.greedy(w, "fewfut")["unserved"])
    print("  (M):", assignment(p, L, x))


if __name__ == "__main__":
    a = sys.argv[1:]
    for i in range(0, len(a), 3):
        check(int(a[i]), int(a[i + 1]), int(a[i + 2]))
