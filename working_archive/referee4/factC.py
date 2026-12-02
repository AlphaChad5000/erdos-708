# Referee check of Counting fact C (independent code).
import sys
from math import gcd
from bisect import bisect_right

def phi(Q):
    return sum(1 for a in range(Q) if gcd(a, Q) == 1)

def m_table_bruteforce(Q, Lmax):
    """m(L) for 0<=L<=Lmax by brute force: min over all Q starting residues
    of the number of integers coprime to Q among L consecutive ones."""
    cop = [1 if gcd(a, Q) == 1 else 0 for a in range(Q)]
    # prefix sums over enough periods
    reps = Lmax // Q + 2
    pre = [0]
    for r in range(reps):
        for a in range(Q):
            pre.append(pre[-1] + cop[a])
    out = []
    for L in range(Lmax + 1):
        out.append(min(pre[a + L] - pre[a] for a in range(Q)))
    return out

def smooth_numbers(primes, bound):
    """all integers in [2,bound] with all prime factors in primes, sorted"""
    res = [1]
    for p in primes:
        new = []
        for v in res:
            w = v
            while w <= bound:
                new.append(w)
                w *= p
        res = new
    res = sorted(v for v in res if v >= 2)
    return res

def run(primes, bound, label):
    print("=== primes", primes, "bound", bound, label)
    n = len(primes)
    for i in range(n):  # levels 0..n-1
        Q = 1
        for p in primes[:i]:
            Q *= p
        R = primes[i:]
        ph = phi(Q)
        # brute-force table for L up to 4Q+5 (at least 60), verify formula + monotone
        Lmax = max(4 * Q + 5, 60) if Q <= 2310 else 2 * Q + 5
        tab = m_table_bruteforce(Q, Lmax)
        mono = all(tab[L] <= tab[L + 1] for L in range(Lmax))
        formula = all(tab[L] == ph * (L // Q) + tab[L % Q] for L in range(Lmax + 1))
        base = tab[:Q]
        def m(L):
            return ph * (L // Q) + base[L % Q]
        sm = smooth_numbers(R, bound)
        fails = []
        tight = []
        for idx, L in enumerate(sm):
            s = idx + 1  # number of R-smooth integers in [2,L]
            mm = m(L)
            if s > mm:
                fails.append((L, s, mm))
            elif s == mm:
                tight.append(L)
        print(f"level {i}: Q={Q} phi={ph} R={R} monotone={mono} formula_ok={formula} "
              f"#smooth L<=bound={len(sm)} fails={fails[:10]} (#fails={len(fails)}) "
              f"tight L={tight[:30]} (#tight={len(tight)})")
        # naive all-L check (not only smooth L) up to NL, with s by bisect, m by formula,
        # AND fully brute-force for L <= Lmax
        NL = 10**6
        bad = []
        for L in range(1, NL + 1):
            s = bisect_right(sm, L)
            if s > m(L):
                bad.append(L)
        badbf = [L for L in range(1, Lmax + 1) if bisect_right(sm, L) > tab[L]]
        print(f"         all L<=1e6 failing: {bad[:20]} (#={len(bad)}); brute-force L<={Lmax} failing: {badbf}")

if __name__ == "__main__":
    run([2, 3, 5, 7, 11], 2**32, "(Fact C as stated)")
    # tail inequalities
    print("33^5 =", 33**5, " 2^32/5 =", 2**32 / 5, " ok:", 33**5 * 5 < 2**32)
    print("(34/33)^5 =", (34 / 33) ** 5, " <2:", 34**5 < 2 * 33**5)
    # ((t+2)/(t+1))^5 decreasing in t, so <2 for all t>=32
    print("phi(Q)/Q:", [(Q, phi(Q), phi(Q) / Q) for Q in (1, 2, 6, 30, 210)], " 8/35 =", 8 / 35)
    print("(8/35-1/5)*L>=48 iff L>=", 48 * 35, " ; 2^32 =", 2**32)
    # check the exponent-count bound s_i(L) <= prod(1+floor(log_p L)) <= (1+t)^5 on samples
    # version with 13
    run([2, 3, 5, 7, 11, 13], 2**64, "(with 13 added)")
    print("tail with 13: 65^6 =", 65**6, " (16/77-1/5)*2^64-480 =", (16 / 77 - 0.2) * 2**64 - 480,
          " need (1+t)^6 <= 2^t/5... at t=64:", 65**6 * 5 < 2**64, " ratio (66/65)^6 =", (66 / 65) ** 6)
    print("phi(2310)/2310 =", phi(2310) / 2310, " 16/77 =", 16 / 77, " phi(2310) =", phi(2310))
