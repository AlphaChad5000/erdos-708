"""Window-adaptive tree greedies: for each window, is there an order of the
primes (chosen after seeing the window) whose blocks are all >= 0?  If yes, the
tree greedy of that order serves every class (treegreedy.py).  Capped blocks.

  python adaptive.py SEED N P L [P L ...]
Windows: random, hostile, centred, and windows with J/n worst for the set S of
all primes but one (n = that prime or twice it), as in tree_fail19.py."""
import sys, random, time
import gm
from treegreedy import Blocks, tree_greedy_fails


def run(seed, N, p, L):
    rng = random.Random(seed)
    inst = gm.Inst(p, L)
    dec = sorted(inst.primes, reverse=True)
    none = 0
    decfail = 0
    t0 = time.time()
    examples = []
    for it in range(N):
        kind = it % 4
        if kind == 0:
            x = gm.random_x(rng)
        elif kind == 1:
            x = gm.hostile_x(inst, rng, mode=rng.randrange(3))
        elif kind == 2:
            x = gm.centred_x(inst, rng, rng.choice([0, 2, 5]))
        else:
            # J/n hostile for a random class n with l = L//n >= p
            n = rng.choice([m for m in inst.ms if L // m >= p and m > 1])
            sub = gm.Inst(p, max(L // n, p))
            y = gm.hostile_x(sub, rng, ell=L // n, mode=rng.randrange(3)) if sub.k else rng.randrange(10 ** 6)
            x = n * y
        w = inst.window(x)
        B = Blocks(w)
        dneg = [v for v, m in B.order_values([inst.primes.index(r) for r in dec]) if v < 0]
        if dneg:
            decfail += 1
        o = B.adaptive()
        if o is None:
            none += 1
            if len(examples) < 3:
                examples.append(x)
    print("p %d L %d: %d windows; decreasing order fails in %d; no adaptive order in %d; examples %s; %.0fs"
          % (p, L, N, decfail, none, examples, time.time() - t0), flush=True)


if __name__ == "__main__":
    seed, N = int(sys.argv[1]), int(sys.argv[2])
    a = sys.argv[3:]
    for i in range(0, len(a), 2):
        run(seed + i, N, int(a[i]), int(a[i + 1]))
