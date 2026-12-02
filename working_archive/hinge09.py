"""Where does the slack in  Lambda(M;P) <= z2(M;P)  sit?   (exploration for Section 9.7)

Lambda(M;P) = sum over pairs q<p of loss(q,p),  loss(q,p) = min(z0(L;P_<q), n_q + Lambda(L;P_<q)),  L = floor(M/(qp)) >= 1.
z2(M;P) = sum over q of |Y_q|,  Y_q = {k <= M : smallest P-prime of k is q, omega_P(k) >= 2}.

For each instance this script computes S_q = sum_{p>q} loss(q,p) and |Y_q| and reports
  (i)   how often S_q > |Y_q| for a single q                      (per-q inequality)
  (ii)  how often a prefix sum  sum_{q'<=q} (|Y_q'| - S_q')  is negative
  (iii) how often a suffix sum  sum_{q'>=q} (|Y_q'| - S_q')  is negative
  (iv)  the largest Lambda/z2.

usage: python hinge09.py family [size] [seed]
"""
import sys, random
from hinge08 import Inst, make


def analyse(M, P):
    I = Inst(M, P)
    P = I.P
    s = len(P)
    idx = {p: i for i, p in enumerate(P)}
    om = bytearray(M + 1)
    small = [0] * (M + 1)
    for p in P:
        for u in range(p, M + 1, p):
            om[u] += 1
            if small[u] == 0:
                small[u] = p
    Y = [0] * s
    for k in range(1, M + 1):
        if om[k] >= 2:
            Y[idx[small[k]]] += 1
    S = [0] * s
    for a in range(1, s - 1):
        q = P[a]
        if q * P[a + 1] > M:
            break
        tot = 0
        for b in range(a + 1, s):
            L = M // (q * P[b])
            if L == 0:
                break
            z = I.cum0[a][L]
            t = a + I.lam(L, a)
            tot += t if t < z else z
        S[a] = tot
    return P, Y, S


def main():
    fam = sys.argv[1] if len(sys.argv) > 1 else "small"
    size = int(sys.argv[2]) if len(sys.argv) > 2 else 120
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rng = random.Random(seed)
    inst = make(fam, size, rng)
    if fam == "small":
        inst = inst[::7]
    n = perq = pre = suf = tot_bad = 0
    worst = None
    ex = []
    for (M, P) in inst:
        P, Y, S = analyse(M, P)
        n += 1
        z2, lam = sum(Y), sum(S)
        if lam > z2:
            tot_bad += 1
        if z2 and (worst is None or lam / z2 > worst[0]):
            worst = (round(lam / z2, 4), M, P[0], P[-1], len(P))
        d = [Y[i] - S[i] for i in range(len(P))]
        if min(d) < 0:
            perq += 1
            if len(ex) < 6:
                i = min(range(len(d)), key=lambda j: d[j])
                ex.append((M, P[0], P[-1], len(P), "q=%d" % P[i], "Y=%d S=%d" % (Y[i], S[i])))
        acc, bad = 0, False
        for v in d:
            acc += v
            bad = bad or acc < 0
        pre += bad
        acc, bad = 0, False
        for v in reversed(d):
            acc += v
            bad = bad or acc < 0
        suf += bad
    print("family %s: %d instances; Lambda > z2 in %d" % (fam, n, tot_bad))
    print("  (i) some q with S_q > |Y_q|: %d   (ii) negative prefix sum: %d   (iii) negative suffix sum: %d" % (perq, pre, suf))
    print("  (iv) largest Lambda/z2:", worst)
    for e in ex:
        print("     per-q failure:", e)


if __name__ == "__main__":
    main()
