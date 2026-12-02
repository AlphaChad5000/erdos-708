"""Exhaustive search over ALL windows for larger M, ASSUMING Lemma Sm.

Assumption used (allowed by the brief): a set of 11-smooth numbers is never a
Hall violator (Lemma Sm).  Hence a violator X with |N(X)| <= 17 contains an
element k0 with 13 | k0 or 17 | k0, and k0 is a 'candidate' (|N(k0)| <= 17).
The script first checks from the exact tables that for this M no multiple
of 17 is ever a candidate.  Then for every window:

   for each candidate k0 = 13*delta:
        c(x,k0) = #{ k != k0 composite : |N(k) u N(k0)| <= 17 }
        a violator X containing k0 has X - {k0} inside that set and
        |X| >= |N(X)| + 1 >= |N(k0)| + 1, so it needs  c(x,k0) >= |N(k0)|.

Windows where c(x,k0) < |N(k0)| for every k0 are clean.  This filter is
vectorised with numpy; every window that survives it gets an exact test:
for each k0 the set C' = {k0} u {k compatible with k0} must be matchable
(a violator through k0 lies inside C').

The filter depends on x only modulo PER = lcm of the periods of the
(k0, k) pairs that are compatible for at least one residue, so 'all
windows' = all residues mod PER (up to the reflection x -> -x-M-1).

usage: python exh13.py MLO MHI [NPROC] [MAXPER]
"""
import sys, time
import numpy as np
from multiprocessing import Pool
from fastwin import Fast
from r5lib import lcm, max_matching, prime_factors

CAP = 17
_cache = {}


def build(M):
    F = Fast(M)
    tabs = {k: (per, table) for k, per, table in F.K}
    # every candidate is 17-smooth (|N(k)| >= P+(k)); so a non-11-smooth
    # violator contains a candidate multiple of 13 or 17
    for k in tabs:
        assert prime_factors(k)[-1] <= 17, k
    k0s = [k for k in tabs if k % 13 == 0 or k % 17 == 0]
    plan = []
    PER = 1
    for k0 in k0s:
        per0, t0 = tabs[k0]
        n0 = np.array([m.bit_count() if m else 99 for m in t0], dtype=np.int16)
        pairs = []
        for k, (per, t) in tabs.items():
            if k == k0:
                continue
            L = lcm(per, per0)
            comp = np.zeros(L, dtype=np.int8)
            anyc = False
            for r in range(L):
                a = t0[r % per0]
                if not a:
                    continue
                b = t[r % per]
                if b and (a | b).bit_count() <= CAP:
                    comp[r] = 1
                    anyc = True
            if anyc:
                pairs.append((k, L, comp))
        # a violator through k0 needs >= |N(k0)| compatible partners in the same
        # window; keep k0 only if it has at least min|N(k0)| partner types at all
        minn0 = min(m.bit_count() for m in t0 if m)
        assert minn0 >= 13
        if len(pairs) >= minn0:
            plan.append((k0, per0, n0, pairs))
            PER = lcm(PER, per0)
            for k, L, comp in pairs:
                PER = lcm(PER, L)
    return F, plan, PER, None


def flagged(plan, s):
    """s: numpy int64 array of x+1.  Returns boolean array of windows surviving the filter."""
    out = np.zeros(len(s), dtype=bool)
    for k0, per0, n0, pairs in plan:
        need = n0[s % per0]
        cnt = np.zeros(len(s), dtype=np.int16)
        for k, L, comp in pairs:
            cnt += comp[s % L]
        out |= cnt >= need
    return out


def work(args):
    M, a, b = args
    if M not in _cache:
        _cache.clear()
        _cache[M] = build(M)
    F, plan, PER, err = _cache[M]
    nfl = 0
    bad = []
    step = 1 << 20
    for lo in range(a, b, step):
        hi = min(b, lo + step)
        s = (np.arange(lo, hi, dtype=np.int64) + 1) % PER
        fl = flagged(plan, s)
        idx = np.nonzero(fl)[0]
        nfl += len(idx)
        kept = {p[0] for p in plan}
        for i in idx:
            x = (lo + int(i)) % PER
            # Exact test that depends only on x mod PER: for each k0, the set
            # C' = {k0} u {k compatible with k0} must be matchable.  (A violator
            # through k0 lies inside C'.  Every k compatible with k0 in this
            # window belongs to a retained pair, so its period divides PER.)
            ks, ms = F.cands(x)
            for i0, k0 in enumerate(ks):
                if k0 not in kept:
                    continue
                sub = [j for j, m in enumerate(ms) if (m | ms[i0]).bit_count() <= CAP]
                size, viol = max_matching([ms[j] for j in sub])
                if viol is not None:
                    bad.append({"M": M, "x": x, "k0": k0,
                                "reached": sorted(ks[sub[v]] for v in viol),
                                "C'": sorted(ks[j] for j in sub)})
    return b - a, nfl, bad


def selfcheck(M, F, plan, PER, n=300):
    """compare the numpy filter with a direct computation on random windows"""
    import random
    rnd = random.Random(M)
    xs = [rnd.randrange(PER) for _ in range(n)]
    s = (np.array(xs, dtype=np.int64) + 1) % PER
    fl = flagged(plan, s)
    kept = {k0 for k0, _, _, _ in plan}
    for x, f in zip(xs, fl):
        ks, ms = F.cands(x)
        direct = False
        for i, k0 in enumerate(ks):
            if k0 not in kept:
                continue
            c = sum(1 for j, m in enumerate(ms) if j != i and (m | ms[i]).bit_count() <= CAP)
            if c >= ms[i].bit_count():
                direct = True
        assert direct == bool(f), (M, x)


def summ(M):
    F, plan, PER, err = build(M)
    k0all = [k for k, per, t in F.K if k % 13 == 0 or k % 17 == 0]
    return M, k0all, [(p[0], len(p[3])) for p in plan], PER


def main():
    mlo = int(sys.argv[1]); mhi = int(sys.argv[2])
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 16
    maxper = int(sys.argv[4]) if len(sys.argv) > 4 else 2_000_000_000
    tot = 0
    ntriv = 0
    nscan = 0
    with Pool(nproc) as pool:
        todo = []
        for M, k0all, plan, PER in pool.imap(summ, range(mlo, mhi + 1), chunksize=2):
            if not plan:
                ntriv += 1
                print(f"M={M}: candidates divisible by 13 or 17: {k0all}; none has enough "
                      f"compatible partner types -> clean for every window", flush=True)
            else:
                todo.append((M, plan, PER))
        for M, plansum, PER in todo:
            t0 = time.time()
            if PER > maxper:
                print(f"M={M} plan={plansum} period={PER} SKIPPED (too large)", flush=True)
                continue
            F, plan, PER, err = build(M)
            selfcheck(M, F, plan, PER)
            c = (-M - 1) // 2
            lo, hi = c, c + PER // 2 + 2
            if hi - lo >= PER:
                lo, hi = 0, PER
            step = max(1 << 16, min(1 << 22, (hi - lo) // (nproc * 3) + 1))
            tasks = [(M, a, min(a + step, hi)) for a in range(lo, hi, step)]
            n = 0; nfl = 0; bad = []
            for cnt, f, b in pool.imap_unordered(work, tasks):
                n += cnt; nfl += f; bad.extend(b)
            tot += n
            nscan += 1
            print(f"M={M} (k0, partner types)={plansum} period={PER} "
                  f"windows={n} survived_filter={nfl} non_matchable={len(bad)} "
                  f"time={time.time()-t0:.0f}s", flush=True)
            for r in bad[:10]:
                print("   ", r, flush=True)
    print(f"TOTAL: M values trivially clean: {ntriv}; M values scanned: {nscan}; windows scanned: {tot}", flush=True)


if __name__ == "__main__":
    main()
