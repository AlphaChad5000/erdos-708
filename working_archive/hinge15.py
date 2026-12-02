"""Candidate potential for general weights, tested node by node (exploration for Section 9.8).

   C3:  u_minus(L, j; Q)  <=  Tm(L, j; Q) := #{k <= L : the largest prime factor of k is in Q and divides k once,
                                                       and c_Q(k) >= j+1}

tested for the plain recursion (hinge14.W2) and for the capped recursion (hinge12.W), at every node visited.
If C3 holds at every node, the top level follows:  sum_p sum_j Tm(L_p, j; P_<p) <= GAIN.

usage: python hinge15.py [D] [n] [seed]
"""
import sys, random
from hinge01 import primes_upto
from hinge12 import W
from hinge14 import W2


def tm_tables(w, lpf):
    """Tm[i][j][L] for j < D, L <= cap[i]"""
    P, c, D = w.P, w.c, w.D
    top = max(w.cap) if w.cap else 0
    pos = {p: t for t, p in enumerate(P)}
    cur = [0] * (top + 1)
    out = []
    for i in range(w.s):
        cap = w.cap[i]
        tabs = [[0] * (cap + 1) for _ in range(D)]
        acc = [0] * D
        for k in range(1, cap + 1):
            if k > 1:
                f = lpf[k]
                t = pos.get(f)
                if t is not None and t < i and (k // f) % f != 0:
                    v = cur[k]
                    if v > D:
                        v = D
                    for j in range(v):
                        acc[j] += 1
            for j in range(D):
                tabs[j][k] = acc[j]
        out.append(tabs)
        q, ci = P[i], c[i]
        for u in range(q, top + 1, q):
            cur[u] += ci
    return out


def main():
    D = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 80
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rng = random.Random(seed)
    pr = primes_upto(300)
    NMAX = 20000
    lpf = [0] * (NMAX + 1)
    for p in range(2, NMAX + 1):
        if lpf[p] == 0:
            for u in range(p, NMAX + 1, p):
                lpf[u] = p
    res = {}
    for name, cls in (("plain", W2), ("capped", W)):
        rng = random.Random(seed)
        tot = bad = 0
        ex = []
        worst = 0.0
        for _ in range(n):
            kind = rng.choice(("rand", "band", "small", "band2"))
            if kind == "rand":
                P = sorted(rng.sample(pr, rng.randint(3, 16)))
            elif kind == "band":
                b = rng.choice(pr[6:])
                a = rng.choice([1, 2, 4, 6, 10, int(b ** 0.5)])
                P = [p for p in pr if a < p <= b][:30]
            elif kind == "band2":
                y = rng.choice([5, 8, 12, 20, 30])
                P = [p for p in pr if y < p <= 2 * y + 6]
            else:
                P = pr[:rng.randint(3, 12)]
            if len(P) < 2:
                continue
            mode = rng.choice(("uniform", "uniform", "random", "twolevel"))
            if mode == "uniform":
                v = rng.randint(1, D)
                c = [v] * len(P)
            elif mode == "random":
                c = [rng.randint(1, D) for _ in P]
            else:
                c = [rng.choice((1, D)) for _ in P]
            M = rng.choice([200, 600, 2000, 6000, 20000])
            w = cls(M, P, c, D)
            if name == "plain":
                w.loss_gain()
            else:
                w.bound()
            Tm = tm_tables(w, lpf)
            for key, val in w.mm.items():
                if not isinstance(key[0], int):
                    continue
                L, j, i = key
                tot += 1
                t = Tm[i][j][L]
                if val > t:
                    bad += 1
                    if len(ex) < 5:
                        ex.append((M, w.P[:i] if i <= 10 else (w.P[0], w.P[i - 1], i), w.c[:i] if i <= 10 else mode, "L=%d j=%d" % (L, j), "u-=%d" % val, "Tm=%d" % t))
                elif t:
                    worst = max(worst, val / t)
        print("D=%d %s recursion: C3 checked at %d nodes, violated at %d; largest u-/Tm among the rest: %.3f" % (D, name, tot, bad, worst))
        for e in ex:
            print("    C3 fails:", e)


if __name__ == "__main__":
    main()
