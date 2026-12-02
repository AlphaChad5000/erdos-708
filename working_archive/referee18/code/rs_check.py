"""(a) and (b): verify (R_S) for the sets of Theorems H and H' by two independent methods,
verify the D_{q0}(l) claims of Theorem H, and run negative controls.

(R_S): for every l>=1 and every K of l consecutive integers,
       #{j in K : j free of S} >= N(l) := #{t <= l : t free of S, t not p-smooth}.
"""
import sys, time, itertools
import numpy as np
from common import primes_below, prod, free_indicator, smooth_over_indicator, not_p_smooth_indicator

LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def gap_method(S, p, full=False):
    """Method 1 (gap method): (R_S) <=> G_c <= x_c for every c with x_c < P.
    Returns (ok, failure_or_None, G array if full)."""
    P = prod(S)
    if P == 1:
        return True, None, None
    f = free_indicator(S, P)
    s = np.nonzero(f)[0].astype(np.int64)  # free residues in [0,P)
    phi = len(s)
    nps = not_p_smooth_indicator(p, P)
    xs = np.nonzero(f & nps)[0]
    xs = xs[xs >= 1]
    s_ext = np.concatenate([s, s + P, s + 2 * P])
    G = None
    if full:
        G = np.empty(phi, dtype=np.int64)
        for c in range(1, phi + 1):
            G[c - 1] = (s_ext[c:c + phi] - s_ext[:phi]).max()
        for c, x in enumerate(xs, start=1):
            if G[c - 1] > x:
                return False, (c, int(x), int(G[c - 1])), G
        return True, None, G
    B = 32
    C = len(xs)
    for c0 in range(1, C + 1, B):
        cs = np.arange(c0, min(C, c0 + B - 1) + 1)
        Gs = np.array([(s_ext[c:c + phi] - s_ext[:phi]).max() for c in cs])
        bad = np.nonzero(Gs > xs[cs - 1])[0]
        if len(bad):
            c = int(cs[bad[0]])
            return False, (c, int(xs[c - 1]), int(Gs[bad[0]])), None
    return True, None, None


def direct_method(S, p, lmax=None):
    """Method 2: for every l < lmax (default P) take the minimum over every window start a in [0,P)
    and compare with N(l) computed by brute force.  Also checks the equivalent form
    Phi_S(l) - Zmin_S(l) <= A_T(l).  Returns (ok, first failure, Zmin array)."""
    P = prod(S)
    if P == 1:
        return True, None, None
    if lmax is None:
        lmax = P
    T = [q for q in primes_below(p) if q not in S]
    span = P + lmax + 1
    f = free_indicator(S, span)
    pref = np.concatenate([[0], np.cumsum(f)]).astype(np.int64)
    nps = not_p_smooth_indicator(p, lmax + 1)
    fl = free_indicator(S, lmax + 1)
    Ncum = np.cumsum(fl & nps)          # N(l) = Ncum[l]  (t=0 excluded since nps[0]=False)
    Phicum = np.cumsum(fl) - (1 if len(S) == 0 else 0)  # Phi_S(l) = #{1<=t<=l free}; index 0 is not free when S nonempty
    Acum = np.cumsum(smooth_over_indicator(T, lmax + 1))
    Zmin = np.zeros(lmax, dtype=np.int64)
    first_fail = None
    a = np.arange(P)
    for l in range(1, lmax):
        z = (pref[a + l] - pref[a]).min()
        Zmin[l] = z
        ok1 = z >= Ncum[l]
        ok2 = (Phicum[l] - z) <= Acum[l]
        if ok1 != ok2:
            raise RuntimeError("forms disagree at l=%d" % l)
        if not ok1 and first_fail is None:
            amin = int(np.argmin(pref[a + l] - pref[a]))
            first_fail = (l, int(z), int(Ncum[l]), amin)
    return first_fail is None, first_fail, Zmin


def check_set(S, p, label=""):
    t0 = time.time()
    P = prod(S)
    ok1, fail1, G = gap_method(S, p, full=(P <= 20000))
    ok2, fail2, Zmin = direct_method(S, p) if P <= 20000 else (None, None, None)
    agree_Z = None
    if G is not None and Zmin is not None:
        # Zmin from gaps: max{c : G_c <= l}
        Zg = np.searchsorted(G, np.arange(P), side="right")
        agree_Z = bool(np.array_equal(Zg[1:], Zmin[1:]))
    log(f"  {label} S={sorted(S)} P={P}: gap={'OK' if ok1 else 'FAIL '+str(fail1)}"
        f"  direct={'n/a' if ok2 is None else ('OK' if ok2 else 'FAIL '+str(fail2))}"
        f"  Zmin(gap)==Zmin(direct): {agree_Z}  [{time.time()-t0:.1f}s]")
    return ok1, ok2, fail1, fail2, agree_Z


def order_sets(order):
    return [frozenset(order[:i]) for i in range(len(order))]


def main():
    log("=== (a) (R_S) for the sets of Theorem H' (decreasing order) ===")
    for p in (13, 17):
        order = sorted(primes_below(p), reverse=True)
        log(f"p={p}, order={order}")
        for S in order_sets(order):
            check_set(S, p)

    log("\n=== (a') (R_S) = condition (R) for Theorem H (increasing order), p <= 11 ===")
    for p in (2, 3, 5, 7, 11):
        order = primes_below(p)
        log(f"p={p}, order={order}")
        for S in order_sets(order):
            check_set(S, p)

    log("\n=== periodicity sanity check: direct method up to l < 3P (no reduction to l<P used) ===")
    for p, S in [(13, frozenset({11})), (13, frozenset({7, 11})), (13, frozenset({5, 7, 11})),
                 (13, frozenset({3, 5, 7, 11})), (17, frozenset({13})), (17, frozenset({11, 13})),
                 (17, frozenset({7, 11, 13})), (17, frozenset({5, 7, 11, 13})),
                 (17, frozenset({3, 5, 7, 11, 13}))]:
        P = prod(S)
        t0 = time.time()
        ok, fail, _ = direct_method(S, p, lmax=3 * P)
        log(f"  p={p} S={sorted(S)} l<{3*P}: {'OK' if ok else 'FAIL '+str(fail)} [{time.time()-t0:.1f}s]")

    log("\n=== (b) D_{q0}(l) = Phi_{q0}(l) - min #q0-rough among l consecutive ===")
    for q0 in (2, 3, 5, 7):
        S = [q for q in primes_below(q0)]
        P = prod(S)
        lmax = 600
        # direct: windows with start a in [1, 2000] (positive integers), not only residues
        A0 = 1
        span = 2000 + lmax + 2
        f = free_indicator(S, span)  # index i <-> integer i
        pref = np.concatenate([[0], np.cumsum(f)])
        D = {}
        for l in range(1, lmax + 1):
            a = np.arange(1, 2001)
            z = (pref[a + l] - pref[a]).min()
            phi_l = int(f[1:l + 1].sum())
            D[l] = phi_l - int(z)
        vals = sorted(set(D.values()))
        log(f"  q0={q0} (period {P}): values of D over 1<=l<={lmax}: {vals}")
        if q0 == 7:
            two = sorted(set(l % 30 for l in D if D[l] == 2))
            log(f"    residues l mod 30 with D=2: {two}; smallest l with D=2: {min(l for l in D if D[l]==2)}")
            # check periodicity mod 30
            per = all(D[l] == D[l + 30] for l in range(1, lmax - 30 + 1))
            log(f"    D periodic mod 30 on this range: {per}")
        if q0 in (3, 5):
            per = all(D[l] == D[l + P] for l in range(1, lmax - P + 1))
            log(f"    D periodic mod {P}: {per}")
    # A_{7,11}(l) >= 2 for l >= 7
    log("  A_{7,11}(l) counts 1,7,49,343,...: A>=2 iff l>=7 (13 >= 7).")

    log("\n=== (e) negative controls ===")
    p = 13
    order = primes_below(p)
    log(f"p=13 increasing order {order}:")
    for S in order_sets(order):
        check_set(S, p)
    p = 19
    order = sorted(primes_below(p), reverse=True)
    log(f"p=19 decreasing order {order}:")
    for S in order_sets(order):
        t0 = time.time()
        ok, fail, _ = gap_method(S, p)
        P = prod(S)
        extra = ""
        if P <= 20000:
            ok2, fail2, _ = direct_method(S, p)
            extra = f" direct={'OK' if ok2 else 'FAIL '+str(fail2)}"
        log(f"  S={sorted(S)} P={P}: gap={'OK' if ok else 'FAIL '+str(fail)}{extra} [{time.time()-t0:.1f}s]")

    with open("../logs/rs_check.log", "w") as fh:
        fh.write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
