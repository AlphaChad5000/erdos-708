"""Per-branch tests for the general-weight induction (exploration for Section 9.8).  Capped recursion of hinge12.

For a "minus" node (L, j, Q) and q in Q with L' = floor(L/q) >= 1, Q' = Q_<q:
     B_q = #{u <= L' : max(0, j+1-c_q) <= c_Q'(u) <= j}
     X_q = [c_q <= j] lam_minus(L', j-c_q; Q') + lam_plus(L', j; Q')
     H_q = #{v <= L' : every prime factor of v is < q, c_Q'(v) >= j+1-c_q}
  P1:  min(B_q, X_q) <= H_q                                         (per branch; implies C3 of hinge15)
For a "plus" node (L, j, Q') reached below the prime q:
  P2:  lam_plus(L, j; Q') <= #{v <= L : every prime factor of v is < q}
  P3:  lam_plus(L, j; Q') <= #{v <= L : every prime factor of v is < q, c_Q'(v) <= j}
For the two children together (case c_q <= j, L' >= q):
  P4:  X_q <= H_q
usage: python hinge16.py [D] [n] [seed]
"""
import sys, random
from hinge01 import primes_upto
from hinge12 import W


def smooth_tables(w, lpf):
    """Hs[a][t][L] = #{v <= L : all prime factors < P[a], c_{P[:a]}(v) >= t}, t = 0..D ;  Sl[a][j][L] = same with c <= j"""
    P, c, D = w.P, w.c, w.D
    top = max(w.cap) if w.cap else 0
    cur = [0] * (top + 1)
    Hs, Sl = [], []
    for a in range(w.s):
        cap = w.cap[a]
        q = P[a]
        hs = [[0] * (cap + 1) for _ in range(D + 1)]
        sl = [[0] * (cap + 1) for _ in range(D)]
        acc = [0] * (D + 1)
        acl = [0] * D
        for v in range(1, cap + 1):
            if v == 1 or lpf[v] < q:
                cv = cur[v]
                for t in range(min(cv, D) + 1):
                    acc[t] += 1
                for j in range(cv, D):
                    acl[j] += 1
            for t in range(D + 1):
                hs[t][v] = acc[t]
            for j in range(D):
                sl[j][v] = acl[j]
        Hs.append(hs)
        Sl.append(sl)
        ci = c[a]
        for u in range(q, top + 1, q):
            cur[u] += ci
    return Hs, Sl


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
    cnt = {"P1": [0, 0], "P2": [0, 0], "P3": [0, 0], "P4": [0, 0]}
    ex = {"P1": [], "P2": [], "P3": [], "P4": []}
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
        w = W(M, P, c, D)
        w.bound()
        Hs, Sl = smooth_tables(w, lpf)
        PP, cc = w.P, w.c
        # plus nodes
        for (L, j, a), val in list(w.mp.items()):
            if a >= w.s or L > w.cap[a]:
                continue
            cnt["P2"][0] += 1
            if val > Hs[a][0][L]:
                cnt["P2"][1] += 1
                if len(ex["P2"]) < 4:
                    ex["P2"].append((M, PP[:a], cc[:a], "below q=%d" % PP[a], "L=%d j=%d" % (L, j), "lam+=%d" % val, "smooth=%d" % Hs[a][0][L]))
            cnt["P3"][0] += 1
            if val > Sl[a][j][L]:
                cnt["P3"][1] += 1
                if len(ex["P3"]) < 4:
                    ex["P3"].append((M, PP[:a], cc[:a], "below q=%d" % PP[a], "L=%d j=%d" % (L, j), "lam+=%d" % val, "smooth,c<=j: %d" % Sl[a][j][L]))
        # branches of minus nodes
        for (L, j, i) in list(w.mm.keys()):
            for a in range(i):
                q = PP[a]
                if q > L:
                    break
                L2 = L // q
                ca = cc[a]
                second = w.cum[a][j][L2]
                if j < ca:
                    B = L2 - second
                    X = 0
                else:
                    B = w.cum[a][j - ca][L2] - second
                    X = w.lam_minus(L2, j - ca, a)
                X += w.lam_plus(L2, j, a)
                H = Hs[a][max(0, j + 1 - ca)][L2]
                cnt["P1"][0] += 1
                if min(B, X) > H:
                    cnt["P1"][1] += 1
                    if len(ex["P1"]) < 4:
                        ex["P1"].append((M, PP[:a], cc[:a], "q=%d c_q=%d" % (q, ca), "L'=%d j=%d" % (L2, j), "B=%d X=%d H=%d" % (B, X, H)))
                if j >= ca and L2 >= q:
                    cnt["P4"][0] += 1
                    if X > H:
                        cnt["P4"][1] += 1
                        if len(ex["P4"]) < 4:
                            ex["P4"].append((M, PP[:a], cc[:a], "q=%d c_q=%d" % (q, ca), "L'=%d j=%d" % (L2, j), "B=%d X=%d H=%d" % (B, X, H)))
    for k in ("P1", "P2", "P3", "P4"):
        print("D=%d %s: checked %d, violated %d" % (D, k, cnt[k][0], cnt[k][1]))
        for e in ex[k]:
            print("     ", e)


if __name__ == "__main__":
    main()
