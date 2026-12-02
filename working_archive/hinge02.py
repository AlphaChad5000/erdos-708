"""Checks for Lemma 9.6 of the note (peeling the primes of P one at a time).

For a set P of primes, a length M and a window I = (x, x+M]:
  Delta = sum_{b in I} (Omega_P(b)-1)^+  -  sum_{k<=M} (Omega_P(k)-2)^+ .
For q in P let Q = {p in P : p < q}, l = floor(M/q), J = {b/q : b in I, q | b} and
  U_q   = #{j in J : some p in Q divides j}
  z2_q  = #{u <= l : Omega_Q(u) >= 2}
  z0_q  = #{u <= floor(M/q^2) : no prime of Q divides u}
  e_q   = number of j >= 2 for which q^j has one more multiple in I than in [1, M]
  T_q   = U_q - z2_q + z0_q + e_q .
Lemma 9.6 claims  Delta = sum_q T_q  exactly.  The script checks this and records how often and by how
much the "level shift"  U_q >= z2_q  fails, for thin and for thick sets P and several kinds of windows.

usage: python hinge02.py [seed] [rounds]
"""
import sys, random
from hinge01 import primes_upto, pfac, crt_window


def omega_table(n, Q):
    """Omega_Q(u) for u = 0..n (index 0 unused)."""
    t = [0] * (n + 1)
    for p in Q:
        pj = p
        while pj <= n:
            for u in range(pj, n + 1, pj):
                t[u] += 1
            pj *= p
    return t


def analyse(M, x, P):
    P = sorted(P)
    lhs = sum(max(sum(e for _, e in pfac(k, P)) - 2, 0) for k in range(1, M + 1))
    rhs = sum(max(sum(e for _, e in pfac(b, P)) - 1, 0) for b in range(x + 1, x + M + 1))
    delta = rhs - lhs
    total = 0
    terms = []
    for i, q in enumerate(P):
        Q = P[:i]
        l = M // q
        first = (x // q + 1)                      # cofactors j with q*j in I
        last = (x + M) // q
        U = sum(1 for j in range(first, last + 1) if any(j % p == 0 for p in Q))
        om = omega_table(l, Q)
        z2 = sum(1 for u in range(1, l + 1) if om[u] >= 2)
        l2 = M // (q * q)
        z0 = sum(1 for u in range(1, l2 + 1) if om[u] == 0)
        e = 0
        qj = q * q
        while qj <= x + M:
            e += ((x + M) // qj - x // qj) - M // qj
            qj *= q
        T = U - z2 + z0 + e
        total += T
        terms.append((q, l, U, z2, z0, e, T))
    return delta, total, terms


def make_P(M, rng, kind):
    pr = primes_upto(M)
    if kind == "all":
        return pr
    if kind == "small":                           # all primes up to a bound
        y = rng.choice([7, 13, 23, 47, int(M ** 0.5) + 1, M // 3 + 2, M // 2 + 1])
        return [p for p in pr if p <= y]
    if kind == "band":                            # all primes in a band
        a = rng.randint(2, max(3, M // 4))
        b = rng.randint(a + 1, M)
        return [p for p in pr if a <= p <= b] or pr[:2]
    k = rng.randint(2, min(len(pr), 12))          # random
    return sorted(rng.sample(pr, k))


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    rounds = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    rng = random.Random(seed)
    for kind in ("random", "band", "small", "all"):
        n = bad_id = neg_delta = 0
        ls_fail = 0
        ls_terms = 0
        worst = None
        worst_T = None
        for _ in range(rounds):
            M = rng.choice([rng.randint(6, 60), rng.randint(60, 250), rng.randint(250, 700)])
            P = make_P(M, rng, kind)
            if len(P) < 2:
                continue
            mode = rng.choice(["rand", "centre", "spread", "spread", "zero"])
            Pw = P if len(P) <= 40 else P[:40]   # the CRT window only pins the 40 smallest primes; the rest follow from x
            x = crt_window(M, Pw, rng, mode)
            delta, total, terms = analyse(M, x, P)
            n += 1
            if delta != total:
                bad_id += 1
            if delta < 0:
                neg_delta += 1
            for (q, l, U, z2, z0, e, T) in terms:
                ls_terms += 1
                if U < z2:
                    ls_fail += 1
                    if worst is None or U - z2 < worst[0]:
                        worst = (U - z2, q, l, M, mode, len(P))
                if worst_T is None or T < worst_T[0]:
                    worst_T = (T, q, l, M, mode, len(P))
        print("%-6s: %d instances; identity failures %d; H2 failures %d; level-shift failures %d of %d terms"
              % (kind, n, bad_id, neg_delta, ls_fail, ls_terms))
        print("        smallest term T_q (T, q, l, M, window, |P|):", worst_T)
        if worst:
            print("        worst level-shift deficit (U-z2, q, l, M, window, |P|):", worst)


if __name__ == "__main__":
    main()
