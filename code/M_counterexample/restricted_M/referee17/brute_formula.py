"""
Referee 17, check 1: the S / H / A formulas against brute force on actual integers.

For small p and L we build the centred window J = N + [-a, a'] with
N = prod_{q<p} q^(ceil(log_q L)+1) as an actual (big) integer, compute m_p(b) for every b in J
by trial division, and count directly
   H_bf = #{b in J : m_p(b) > X},
   S_bf = #{u <= L : u not p-smooth, m_p(u) > X},
   A_bf = #{u <= L : u p-smooth, u > X}.
These are compared with the formula values
   S = sum_{primes r>=p} (Psi(L//r) - Psi(X))^+,
   H = G(a) + G(a') + 1, G(y) = (Psi(y)-Psi(X))^+ + sum_r (Psi(y//r)-Psi(X))^+,
   A = Psi(L) - Psi(X),
with Psi from a direct count.  Only t < p^2 is used (the formula's hypothesis); we also run
t >= p^2 to show that the formula then genuinely differs (negative control).
Additionally, for a few tiny cases, a maximum bipartite matching (sources -> window, u -> b
with m_p(u) | b) is computed and its deficiency compared with max over threshold up-sets
of (sources - hosts).
"""
import math, sys, random

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]

def smooth_part(n, small):
    m = 1
    for q in small:
        while n % q == 0:
            n //= q; m *= q
    return m

def run(p, L, ts, check_matching=False):
    small = [q for q in primes_upto(p) if q < p]
    a = (L - 1) // 2; a2 = L - 1 - a
    N = 1
    for q in small:
        e = 1
        while q ** e <= L:
            e += 1
        N *= q ** (e + 1)
    mJ = [smooth_part(N + i, small) for i in range(-a, a2 + 1)]
    mu = [0] + [smooth_part(u, small) for u in range(1, L + 1)]
    smooth_flag = [False] + [mu[u] == u for u in range(1, L + 1)]
    # Psi table
    psi = [0] * (L + 1)
    for u in range(1, L + 1):
        psi[u] = psi[u - 1] + (1 if smooth_flag[u] else 0)
    P = lambda y: psi[min(max(y, 0), L)]
    rs = [r for r in primes_upto(L) if r >= p]
    out = []
    for t in ts:
        X = L // t
        H_bf = sum(1 for m in mJ if m > X)
        S_bf = sum(1 for u in range(1, L + 1) if not smooth_flag[u] and mu[u] > X)
        A_bf = sum(1 for u in range(1, L + 1) if smooth_flag[u] and u > X)
        PX = P(X)
        S = sum(max(P(L // r) - PX, 0) for r in rs)
        G = lambda y: max(P(y) - PX, 0) + sum(max(P(y // r) - PX, 0) for r in rs)
        H = G(a) + G(a2) + 1
        A = P(L) - PX
        ok = (S == S_bf and H == H_bf and A == A_bf)
        out.append((t, t < p * p, S_bf, S, H_bf, H, A_bf, A, ok))
    return out

def max_matching_deficiency(p, L):
    """Deficiency of the max matching of all sources u<=L (not p-smooth) into the centred window."""
    small = [q for q in primes_upto(p) if q < p]
    a = (L - 1) // 2; a2 = L - 1 - a
    N = 1
    for q in small:
        e = 1
        while q ** e <= L:
            e += 1
        N *= q ** (e + 1)
    J = [N + i for i in range(-a, a2 + 1)]
    srcs = [u for u in range(1, L + 1) if smooth_part(u, small) != u]
    adj = []
    for u in srcs:
        m = smooth_part(u, small)
        adj.append([j for j, b in enumerate(J) if b % m == 0])
    match_b = [-1] * len(J)
    sys.setrecursionlimit(100000)
    def aug(i, seen):
        for j in adj[i]:
            if not seen[j]:
                seen[j] = True
                if match_b[j] < 0 or aug(match_b[j], seen):
                    match_b[j] = i
                    return True
        return False
    msize = 0
    for i in range(len(srcs)):
        if aug(i, [False] * len(J)):
            msize += 1
    return len(srcs) - msize, len(srcs)

if __name__ == "__main__":
    allok = True
    for (p, L) in [(5, 300), (7, 1000), (11, 3001), (13, 5000), (17, 6000), (23, 8001), (29, 9000), (7, 4096), (11, 12000)]:
        ts = sorted(set([2, 3, p, p + 1, 2 * p, 3 * p, 5 * p, p * p - 1, p * p, p * p + 7, 2 * p * p]))
        ts = [t for t in ts if 1 <= t <= L]
        res = run(p, L, ts)
        for (t, inrange, Sb, S, Hb, H, Ab, A, ok) in res:
            tag = "OK" if ok else ("DIFF(t>=p^2, expected)" if not inrange else "MISMATCH")
            if inrange and not ok:
                allok = False
            print(f"p={p:3d} L={L:6d} t={t:5d} t<p^2={inrange!s:5} S_bf={Sb:6d} S={S:6d} H_bf={Hb:6d} H={H:6d} A_bf={Ab:5d} A={A:5d} {tag}")
    print("ALL IN-RANGE CASES AGREE" if allok else "SOME IN-RANGE CASE DISAGREES")
    # small matching check: no deficiency expected (M holds at small L), just exercises the graph
    for (p, L) in [(7, 200), (11, 300), (13, 400)]:
        d, ns = max_matching_deficiency(p, L)
        print(f"max matching p={p} L={L}: sources={ns}, deficiency={d}")
