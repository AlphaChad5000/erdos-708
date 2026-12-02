# Referee 15, test 2: Step 3 of Lemma H.
#  (A) sum_a m_a <= #{k<=L : P+(k) in H}, with Lambda from its recursive definition;
#      also Lambda <= U ([C4]) and the per-a statement m_a <= #{k<=L: P+(k)=a}.
#  (B) the explicit injection: kinds (i) and (ii); all images distinct, <= L, P+(k)=a,
#      |V_a| >= min(z0, n_a), |V(D)| >= m_D ([C5]).
#  (C) [C3] directly on every window position for small Q:
#      Z(K;Q) >= z0(l;Q) - |Q| - Lambda(l;Q).
import sys, time, itertools, random
import numpy as np
from multiprocessing import Pool
from common import primes_upto, z0, z0_brute, Lam, U_val, even_subsets, spf_sieve

NMAX = 200000
NPROC = int(sys.argv[1]) if len(sys.argv) > 1 else 18
_SPF = None
_GPF = None


def init():
    global _SPF, _GPF
    _SPF = spf_sieve(NMAX)
    g = np.zeros(NMAX + 1, dtype=np.int64)
    g[1] = 1
    spf = _SPF
    for u in range(2, NMAX + 1):
        q = u // int(spf[u])
        g[u] = max(int(spf[u]), int(g[q])) if q > 1 else int(spf[u])
    _GPF = g


def check_instance(args):
    H, L, do_inj = args
    H = tuple(sorted(H))
    Hset = set(H)
    gpf = _GPF
    out = dict(H=H, L=L, ok=True, msg="")
    sum_m = 0
    images = set()
    n_img = 0
    per_a_fail = 0
    for i, a in enumerate(H):
        la = L // a
        if la < 1:
            continue
        Q = H[:i]
        na = i
        z = z0(la, Q)
        if la <= 3000 and z != z0_brute(la, Q):
            out["ok"] = False; out["msg"] += "z0 mismatch;"
        lam = Lam(la, Q)
        u = U_val(la, Q)
        if lam > u or lam < 0:
            out["ok"] = False; out["msg"] += "Lam>U at a=%d;" % a
        ma = min(z, na + lam)
        sum_m += ma
        cnt_a = int(np.count_nonzero(gpf[1:L + 1] == a))
        if ma > cnt_a:
            per_a_fail += 1
        if do_inj:
            # omega_H(v) for v <= la
            om = np.zeros(la + 1, dtype=np.int64)
            for h in H:
                if h <= la:
                    om[h::h] += 1
            # kind (i)
            need = min(z, na)
            Va = []
            v = 1
            while len(Va) < need and v <= la:
                if gpf[v] < a and om[v] <= 1:
                    Va.append(v)
                v += 1
            if len(Va) < need:
                out["ok"] = False; out["msg"] += "|V_a|<need at a=%d;" % a
            mine = []
            for v in Va[:need]:
                mine.append(a * v)
            # kind (ii)
            usum = 0
            omQ = np.zeros(la + 1, dtype=np.int64)
            for h in Q:
                if h <= la:
                    omQ[h::h] += 1
            for D, prod in even_subsets(la, Q):
                rD = D[0]
                Qr = tuple(r for r in Q if r < rD)
                LD = la // prod
                mD = min(len(Qr), z0(LD, Qr))
                usum += mD
                if mD == 0:
                    continue
                got = 0
                v = 1
                while got < mD and v <= LD:
                    if gpf[v] < rD and omQ[v] <= 1:
                        mine.append(a * prod * v)
                        got += 1
                    v += 1
                if got < mD:
                    out["ok"] = False; out["msg"] += "|V(D)|<m_D at a=%d D=%s;" % (a, D)
            if usum != u:
                out["ok"] = False; out["msg"] += "U mismatch;"
            if len(mine) != need + u:
                out["ok"] = False; out["msg"] += "count mismatch;"
            if len(mine) < ma:
                out["ok"] = False; out["msg"] += "fewer images than m_a;"
            for k in mine:
                if k > L or gpf[k] != a or (k // a) % a == 0:
                    out["ok"] = False; out["msg"] += "bad image %d for a=%d;" % (k, a)
                if k in images:
                    out["ok"] = False; out["msg"] += "duplicate image %d;" % k
                images.add(k)
            n_img += len(mine)
    cntH = int(np.count_nonzero(np.isin(gpf[1:L + 1], np.array(H))))
    out["sum_m"] = sum_m
    out["cntH"] = cntH
    out["n_img"] = n_img
    out["per_a_fail"] = per_a_fail
    if sum_m > cntH:
        out["ok"] = False; out["msg"] += "CLAIM FAILS sum_m=%d > %d;" % (sum_m, cntH)
    if do_inj and n_img > cntH:
        out["ok"] = False; out["msg"] += "more images than targets;"
    return out


def c3_all_windows(args):
    Q, lmax = args
    Q = tuple(sorted(Q))
    per = 1
    for q in Q:
        per *= q
    n = per + lmax + 1
    free = np.ones(n, dtype=np.int8)
    for q in Q:
        free[::q] = 0
    cs = np.zeros(n + 1, dtype=np.int32)
    np.cumsum(free, out=cs[1:])
    worst = None
    eq = 0
    bad = 0
    for l in range(1, lmax + 1):
        mw = int((cs[l + 1:l + 1 + per] - cs[1:1 + per]).min())
        bound = z0(l, Q) - len(Q) - Lam(l, Q)
        s = mw - bound
        if s < 0:
            bad += 1
        if s == 0:
            eq += 1
        if worst is None or s < worst[0]:
            worst = (s, l, Q)
    return (bad, eq, worst, lmax)


def main():
    t0 = time.time()
    random.seed(1502)
    jobs = []
    pr = primes_upto(31)
    Ls = [1, 2, 3, 5, 6, 7, 10, 12, 15, 20, 24, 30, 36, 42, 50, 60, 77, 90, 105, 120, 143, 150, 180, 210, 256, 300, 360, 420, 500,
          630, 777, 1000, 1500, 2310, 3000, 5000]
    for k in range(1, len(pr) + 1):
        for H in itertools.combinations(pr, k):
            for L in Ls:
                jobs.append((H, L, True))
    n1 = len(jobs)
    pr2 = primes_upto(300)
    for _ in range(4000):
        k = random.randint(1, 14)
        H = tuple(sorted(random.sample(pr2, k)))
        L = random.choice([random.randint(1, 500), random.randint(500, 20000), random.randint(20000, 200000)])
        jobs.append((H, L, True))
    # initial segments of the primes and bands, large L
    for pmax in [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 71, 83, 97, 127, 199, 293]:
        Hs = primes_upto(pmax)
        for L in [1000, 7919, 30030, 65536, 100003, 200000]:
            jobs.append((tuple(Hs), L, True))
        for lo in [3, 5, 7, 11, 13, 17]:
            Hb = tuple(h for h in Hs if h >= lo)
            if Hb:
                for L in [5000, 50000, 200000]:
                    jobs.append((Hb, L, True))
    print("instances:", len(jobs), "(all subsets of primes<=31 x %d lengths: %d)" % (len(Ls), n1), flush=True)
    nbad = 0
    tot_img = 0
    worst = None
    eq = 0
    per_a_fail = 0
    npos = 0
    worstr = None
    with Pool(NPROC, initializer=init) as pool:
        for o in pool.imap_unordered(check_instance, jobs, chunksize=50):
            if not o["ok"]:
                nbad += 1
                if nbad <= 20:
                    print("BAD", o, flush=True)
            tot_img += o["n_img"]
            per_a_fail += o["per_a_fail"]
            s = o["cntH"] - o["sum_m"]
            if o["sum_m"] > 0:
                npos += 1
                if s == 0:
                    eq += 1
                if worst is None or s < worst[0]:
                    worst = (s, o["H"], o["L"], o["sum_m"], o["cntH"])
                rr = o["cntH"] / o["sum_m"]
                if worstr is None or rr < worstr[0]:
                    worstr = (rr, o["H"], o["L"], o["sum_m"], o["cntH"])
    print("(A),(B): bad instances:", nbad, " images built:", tot_img)
    print("   instances with sum m_a > 0:", npos, "; among them equality:", eq)
    print("   smallest #{k<=L: P+(k) in H} - sum m_a (slack, H, L, sum m_a, count):", worst)
    print("   smallest ratio count / sum m_a:", worstr)
    print("   number of (instance, a) with m_a > #{k<=L: P+(k)=a} (per-a statement, claimed by the proof):", per_a_fail)
    print("time %.1fs" % (time.time() - t0), flush=True)

    # (C)
    jobs = []
    pr = primes_upto(29)
    for k in range(1, len(pr) + 1):
        for Q in itertools.combinations(pr, k):
            per = 1
            for q in Q:
                per *= q
            if per <= 2 * 10 ** 6:
                jobs.append((Q, 400))
    bad = 0; eq = 0; worst = None; npairs = 0
    with Pool(NPROC) as pool:
        for (b, e, w, lmax) in pool.imap_unordered(c3_all_windows, jobs, chunksize=4):
            bad += b; eq += e; npairs += lmax
            if worst is None or w[0] < worst[0]:
                worst = w
    print("(C) [C3] on every window position: sets Q:", len(jobs), " pairs (Q,l):", npairs, " violations:", bad,
          " equality cases:", eq, " smallest slack:", worst)
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
