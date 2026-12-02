# Referee 15, test 3: inequality (*) of Proposition T, directly, and the two case inequalities.
#   (*)  sum_{a in S} (w(a)-2)^+ <= sum_{b in I} (w(b)-1)^+ ,  S = all a <= M with Omega(a) = 3
#        (the worst S for a given M: terms are >= 0 and elements with Omega <= 2 contribute 0).
#   Case A (pair (p,2)):  #{a = p^2 r3 <= M, r3 >= p prime} * l(z_p,z_p) <= sum_{c in I/p^2} l(w_<p(c)+z_p, z_p)
#   Case B (pair (p,1)):  sum_{a = r1 p r3 <= M, r1<p<=r3} l(z_r1,z_p)   <= sum_{c in I/p}   l(w_<p(c), z_p)
#   [C2] identity:        sum_b (w(b)-1)^+ = sum_p sum_j sum_{c in I/p^j} l(w_<p(c)+(j-1)z_p, z_p)
# All arithmetic is exact: weights are integers in units of 1/D.
# Windows: x = 0, random x (small and huge), x = N - t around a number N divisible by every q^e <= big,
# and "virtual" windows given by one offset t_q per prime (v_q(x+i) = v_q(t_q+i)); every such choice is
# realised by a real x (Chinese remainder theorem), and a coordinate search over the t_q minimises the
# right side of (*).  Primes above M get weight 0 (they can only raise the right side).
import sys, time, random, math
import numpy as np
from multiprocessing import Pool
from common import primes_upto, factor

D = 840


def vq(n, q):
    e = 0
    while n % q == 0:
        n //= q
        e += 1
    return e


def real_window_vals(x, M, primes):
    V = np.zeros((len(primes), M), dtype=np.int64)
    for k, q in enumerate(primes):
        pe = q
        while pe <= x + M:
            first = (x // pe + 1) * pe
            idx = first - x - 1
            if idx < M:
                idx = int(idx)
                if pe < M:
                    V[k, idx::int(pe)] += 1
                else:
                    V[k, idx] += 1
            pe *= q
    return V


def pattern(q, M):
    """pattern of q-adic valuations for the virtual windows; returns (pat, modulus), offsets t in [0, modulus),
    v_q(x+i) := pat[t+i].
    * q(q-1) >= M: a window has fewer than q multiples of q, so all of them can have valuation exactly 1
      (choose x mod q^2 suitably): pat = indicator of the multiples of q, modulus q.
    * otherwise: pat[j] = v_q(j), modulus q^E with q^E > M minimal (the at most one j = q^E in range gets valuation E)."""
    if q * (q - 1) >= M:
        n = q + M + 1
        pat = np.zeros(n, dtype=np.int64)
        pat[q::q] = 1
        return pat, q
    E = 1
    while q ** E <= M:
        E += 1
    mod = q ** E
    n = mod + M + 1
    pat = np.zeros(n, dtype=np.int64)
    pe = q
    while pe < n:
        pat[pe::pe] += 1
        pe *= q
    pat[0] = 0
    return pat, mod


def virtual_vals(offsets, M, primes, pats):
    V = np.zeros((len(primes), M), dtype=np.int64)
    for k, q in enumerate(primes):
        pat, mod = pats[k]
        t = offsets[k]
        V[k] = pat[t + 1:t + 1 + M]
    return V


class Sources:
    def __init__(self, M, primes):
        self.M = M
        self.primes = primes
        idx = {q: k for k, q in enumerate(primes)}
        self.trip = []           # (k1,k2,k3) for a with Omega = 3
        self.caseA = {}          # k(p) -> count
        self.caseB = {}          # k(p) -> list of k(r1)
        for a in range(8, M + 1):
            f = factor(a)
            if len(f) == 3:
                k1, k2, k3 = idx[f[0]], idx[f[1]], idx[f[2]]
                self.trip.append((k1, k2, k3))
                if f[0] == f[1]:
                    self.caseA[k2] = self.caseA.get(k2, 0) + 1
                else:
                    self.caseB.setdefault(k2, []).append(k1)
        self.trip = np.array(self.trip, dtype=np.int64).reshape(-1, 3)


def ellv(s, z):
    return np.maximum(s + z - D, 0) - np.maximum(s - D, 0)


def evaluate(src, z, V):
    """returns dict with lhs, rhs, identity ok, min slack caseA / caseB, booleans."""
    primes = src.primes
    z = np.asarray(z, dtype=np.int64)
    w = z @ V
    rhs = int(np.maximum(w - D, 0).sum())
    if len(src.trip):
        wa = z[src.trip[:, 0]] + z[src.trip[:, 1]] + z[src.trip[:, 2]]
        lhs = int(np.maximum(wa - 2 * D, 0).sum())
        termsum = int(np.maximum(z[src.trip[:, 0]] + z[src.trip[:, 1]] - D, 0).sum())
    else:
        lhs = 0; termsum = 0
    # inner sums
    wlt = np.zeros(V.shape[1], dtype=np.int64)
    tot_inner = 0
    okA = True; okB = True
    minA = None; minB = None
    for k in range(len(primes)):
        zk = int(z[k])
        vmax = int(V[k].max()) if V.shape[1] else 0
        inner1 = 0; inner2 = 0
        for j in range(1, vmax + 1):
            sel = V[k] >= j
            s = int(ellv(wlt[sel] + (j - 1) * zk, zk).sum())
            tot_inner += s
            if j == 1:
                inner1 = s
            if j == 2:
                inner2 = s
        if k in src.caseA:
            tA = src.caseA[k] * int(ellv(np.int64(zk), zk))
            if tA > inner2:
                okA = False
            if tA > 0 and (minA is None or inner2 - tA < minA[0]):
                minA = (inner2 - tA, primes[k], tA, inner2)
        if k in src.caseB:
            r1 = np.array(src.caseB[k], dtype=np.int64)
            tB = int(ellv(z[r1], zk).sum())
            if tB > inner1:
                okB = False
            if tB > 0 and (minB is None or inner1 - tB < minB[0]):
                minB = (inner1 - tB, primes[k], tB, inner1)
        wlt = wlt + zk * V[k]
    return dict(lhs=lhs, rhs=rhs, termsum=termsum, ident=(tot_inner == rhs), okA=okA, okB=okB, minA=minA, minB=minB)


def descend(src, z, M, primes, pats, offsets, sweeps=3, rng=None):
    """coordinate search over the offsets t_q to minimise sum_b (w(b)-1)^+ ; returns offsets."""
    z = np.asarray(z, dtype=np.int64)
    V = virtual_vals(offsets, M, primes, pats)
    w = z @ V
    best = int(np.maximum(w - D, 0).sum())
    order = list(range(len(primes)))
    for _ in range(sweeps):
        improved = False
        if rng:
            rng.shuffle(order)
        for k in order:
            zk = int(z[k])
            if zk == 0:
                continue
            q = primes[k]
            pat, mod = pats[k]
            base = w - zk * V[k]
            ncand = mod
            # rows t = 0..ncand-1 : pat[t+1 .. t+M]
            win = np.lib.stride_tricks.sliding_window_view(pat[1:], M)[:ncand]
            if ncand * M > 4_000_000:
                vals = np.empty(ncand, dtype=np.int64)
                step = max(1, 4_000_000 // M)
                for s0 in range(0, ncand, step):
                    vals[s0:s0 + step] = np.maximum(base[None, :] + zk * win[s0:s0 + step] - D, 0).sum(axis=1)
            else:
                vals = np.maximum(base[None, :] + zk * win - D, 0).sum(axis=1)
            t = int(vals.argmin())
            if int(vals[t]) < best:
                best = int(vals[t])
                offsets[k] = t
                V[k] = pat[t + 1:t + 1 + M]
                w = base + zk * V[k]
                improved = True
        if not improved:
            break
    return offsets, best


def weight_families(primes, M, rng):
    n = len(primes)
    fam = []
    fam.append(("all 1", [D] * n))
    fam.append(("all 1/2", [D // 2] * n))
    fam.append(("all 1/2+", [D // 2 + 1] * n))
    fam.append(("all 2/3", [2 * D // 3] * n))
    fam.append(("all 2/3+", [2 * D // 3 + 1] * n))
    fam.append(("all 3/4", [3 * D // 4] * n))
    fam.append(("all 1/3+", [D // 3 + 1] * n))
    for dens in (0.2, 0.5, 0.8):
        fam.append(("0/1 dens %.1f" % dens, [D if rng.random() < dens else 0 for _ in range(n)]))
    fam.append(("0/1 small primes", [D if q * q <= M else 0 for q in primes]))
    fam.append(("0/1 large primes", [0 if q * q <= M else D for q in primes]))
    fam.append(("1/2+ on random half", [D // 2 + 1 if rng.random() < 0.5 else 0 for _ in range(n)]))
    fam.append(("1/2+ small, 1 large", [D // 2 + 1 if q * q <= M else D for q in primes]))
    fam.append(("1 small, 1/2+ large", [D if q * q <= M else D // 2 + 1 for q in primes]))
    for _ in range(2):
        ksel = set(rng.sample(range(n), min(n, rng.randint(2, 6))))
        fam.append(("few primes weight 1", [D if k in ksel else 0 for k in range(n)]))
        fam.append(("few primes random", [rng.randint(D // 2, D) if k in ksel else 0 for k in range(n)]))
    for _ in range(3):
        fam.append(("uniform random", [rng.randint(0, D) for _ in range(n)]))
    fam.append(("random in [1/2,1]", [rng.randint(D // 2, D) for _ in range(n)]))
    fam.append(("random multiples of 1/12", [70 * rng.randint(0, 12) for _ in range(n)]))
    fam.append(("decreasing", [max(0, D - (D * k) // max(1, n)) for k in range(n)]))
    fam.append(("increasing", [(D * (k + 1)) // n for k in range(n)]))
    return fam


def run_M(args):
    M, seed = args
    rng = random.Random(seed)
    primes = primes_upto(M)
    src = Sources(M, primes)
    pats = [pattern(q, M) for q in primes]
    # N divisible by q^e with q^e > M^2 for every prime q <= M
    N = 1
    for q in primes:
        e = 1
        while q ** e <= M * M:
            e += 1
        N *= q ** e
    stats = dict(M=M, n=0, viol=0, ident_fail=0, A_fail=0, B_fail=0, min_delta=None, minA=None, minB=None, min_ratio=None)

    def record(name, z, V, tag):
        r = evaluate(src, z, V)
        stats["n"] += 1
        d = r["rhs"] - r["lhs"]
        if d < 0 or r["lhs"] > r["termsum"]:
            stats["viol"] += 1
            print("VIOLATION (*)", M, name, tag, r, flush=True)
        if not r["ident"]:
            stats["ident_fail"] += 1
        if not r["okA"]:
            stats["A_fail"] += 1
            print("VIOLATION case A", M, name, tag, r, flush=True)
        if not r["okB"]:
            stats["B_fail"] += 1
            print("VIOLATION case B", M, name, tag, r, flush=True)
        if r["lhs"] > 0:
            if stats["min_delta"] is None or d < stats["min_delta"][0]:
                stats["min_delta"] = (d, r["lhs"], r["rhs"], M, name, tag)
            ratio = r["rhs"] / r["lhs"]
            if stats["min_ratio"] is None or ratio < stats["min_ratio"][0]:
                stats["min_ratio"] = (ratio, r["lhs"], r["rhs"], M, name, tag)
        for key in ("minA", "minB"):
            if r[key] is not None:
                rel = r[key][3] / r[key][2]
                if stats[key] is None or rel < stats[key][0]:
                    stats[key] = (rel, r[key], M, name, tag)

    for name, z in weight_families(primes, M, rng):
        z = np.array(z, dtype=np.int64)
        # real windows
        xs = [0, 1, M, rng.randint(0, 10 ** 6), rng.randint(0, 10 ** 12), rng.randint(0, 10 ** 30)]
        for t in (0, 1, M // 2, M // 2 + 1, M - 1, M, rng.randint(0, M)):
            xs.append(N - t)
            xs.append(3 * N - t)
        for x in xs:
            V = real_window_vals(x, M, primes)
            record(name, z, V, "x=%s" % (x if x < 10 ** 15 else "big"))
        # adversarial virtual windows
        for rep in range(3):
            if rep == 0:
                offs = [0] * len(primes)          # start from the initial segment {1..M}
            else:
                offs = [rng.randrange(pats[k][1]) for k in range(len(primes))]
            offs, best = descend(src, z, M, primes, pats, offs, sweeps=3, rng=rng)
            V = virtual_vals(offs, M, primes, pats)
            record(name, z, V, "descent")
    return stats


def main():
    t0 = time.time()
    Ms = list(range(8, 81)) + [84, 90, 96, 100, 105, 120, 128, 144, 150, 168, 180, 200, 210, 240, 256, 300, 360, 420, 500, 600, 750, 1000]
    jobs = [(M, 1000 + M) for M in Ms]
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 18
    tot = 0; viol = 0; idf = 0; af = 0; bf = 0
    md = None; mr = None; mA = None; mB = None
    with Pool(nproc) as pool:
        for s in pool.imap_unordered(run_M, sorted(jobs, key=lambda j: -j[0]), chunksize=1):
            tot += s["n"]; viol += s["viol"]; idf += s["ident_fail"]; af += s["A_fail"]; bf += s["B_fail"]
            if s["min_delta"] and (md is None or s["min_delta"][0] < md[0]):
                md = s["min_delta"]
            if s["min_ratio"] and (mr is None or s["min_ratio"][0] < mr[0]):
                mr = s["min_ratio"]
            if s["minA"] and (mA is None or s["minA"][0] < mA[0]):
                mA = s["minA"]
            if s["minB"] and (mB is None or s["minB"][0] < mB[0]):
                mB = s["minB"]
            print("M=%d done: n=%d viol=%d  min_ratio=%s" % (s["M"], s["n"], s["viol"], s["min_ratio"]), flush=True)
    print("TOTAL (weight, window) cases:", tot, " violations of (*):", viol, " [C2]-identity failures:", idf,
          " case A failures:", af, " case B failures:", bf)
    print("smallest rhs-lhs with lhs>0 (units 1/%d):" % D, md)
    print("smallest rhs/lhs with lhs>0:", mr)
    print("tightest case A (inner sum / source terms, (slack, p, terms, inner), M, weights, window):", mA)
    print("tightest case B:", mB)
    print("time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
