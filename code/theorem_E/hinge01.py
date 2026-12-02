"""Checks for Section 9 of the note (the hinge inequality with 0/1 weights).

For a set P of primes, a length M and a window I = (x, x+M]:
  LHS = sum_{k<=M} (Omega_P(k) - 2)^+ ,   RHS = sum_{b in I} (Omega_P(b) - 1)^+ .
(H2 for 0/1 weights) says LHS <= RHS.

part 1  identity:   RHS - LHS = E + S(I;P) - S0 + S2   (exact), where S(I;P) = #{b in I coprime to P},
        S0 = #{k<=M : Omega_P(k)=0}, S2 = #{k<=M : Omega_P(k)>=2}, E = number of prime powers p^j (p in P)
        with one more multiple in I than in [1,M].
part 2  pair inequality used for thin sets: for q<p in P,
        sigma(q,p) = #{b in I : q is the smallest P-prime of b and p | b}
        tau(q,p)   = #{k<=M : q is the smallest P-prime of k, p | k, and some P-prime r | k has q<r<p}
        Theorem A claims sigma >= tau for every pair whenever sum_{p in P} 1/p <= 1/2.
part 3  the same on sets with larger sum 1/p, to see where the pairwise inequality stops (H2 itself is also recorded).
part 4  forest certificate: for a spanning star at any a in P, RHS >= sum_{p != a} floor(M/(a p)).

usage: python hinge01.py [seed] [rounds]
"""
import sys, random
from math import gcd, prod

def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(2, n + 1) if s[i]]

def pfac(n, P):
    """list of (p, e) for p in P dividing n (P sorted)."""
    out = []
    for p in P:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out.append((p, e))
    return out

def analyse(M, x, P):
    P = sorted(P)
    lhs = rhs = 0
    S0 = S2 = SI = 0
    sigma, tau = {}, {}
    for k in range(1, M + 1):
        f = pfac(k, P)
        om = sum(e for _, e in f)
        lhs += max(om - 2, 0)
        S0 += (om == 0)
        S2 += (om >= 2)
        for l in range(2, len(f)):
            key = (f[0][0], f[l][0])
            tau[key] = tau.get(key, 0) + 1
    for b in range(x + 1, x + M + 1):
        f = pfac(b, P)
        om = sum(e for _, e in f)
        rhs += max(om - 1, 0)
        SI += (om == 0)
        for l in range(1, len(f)):
            key = (f[0][0], f[l][0])
            sigma[key] = sigma.get(key, 0) + 1
    E = 0
    for p in P:
        pj = p
        while pj <= x + M:
            E += ((x + M) // pj - x // pj) - M // pj
            pj *= p
    return lhs, rhs, S0, S2, SI, E, sigma, tau

def crt_window(M, P, rng, mode):
    """x with prescribed residues: 'rand', 'centre' (a common multiple in the middle),
    'spread' (multiples of different primes pushed apart greedily), 'zero'."""
    if mode == "zero":
        return rng.randrange(0, 3)
    x, mod = 0, 1
    occupied = set()
    for p in P:
        if mode == "rand":
            r = rng.randrange(p)
        elif mode == "centre":
            r = (-(M // 2)) % p                 # x + M//2 divisible by p
        else:                                   # spread: choose the residue whose multiples hit the fewest occupied spots
            best, bestr = None, 0
            cand = range(p) if p <= 60 else [rng.randrange(p) for _ in range(40)]
            for r0 in cand:
                first = (-r0) % p or p          # positions i in 1..M with x+i = 0 mod p  <=>  i = -x mod p
                hits = sum(1 for i in range(first, M + 1, p) if i in occupied)
                if best is None or hits < best:
                    best, bestr = hits, r0
            r = bestr
            first = (-r) % p or p
            occupied.update(range(first, M + 1, p))
        # combine x = r mod p
        while x % p != r:
            x += mod
        mod *= p
    return x + mod * rng.randrange(0, 3)

def thin_set(M, rng, lam):
    pr = primes_upto(M)
    rng.shuffle(pr)
    if rng.random() < 0.5:                      # prefer small primes sometimes (they matter most)
        pr.sort(key=lambda p: p * rng.random())
    P, s = [], 0.0
    for p in pr:
        if s + 1.0 / p <= lam:
            P.append(p)
            s += 1.0 / p
        if len(P) >= 14:
            break
    return sorted(P)

def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    rounds = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    rng = random.Random(seed)
    for lam, label in ((0.5, "sum 1/p <= 1/2 (Theorem A)"), (1.0, "sum 1/p <= 1"), (3.0, "sum 1/p <= 3 (thick)")):
        n = bad_id = bad_pair = bad_h2 = bad_star = 0
        worst_pair = None
        min_slack = None
        for _ in range(rounds):
            M = rng.choice([rng.randint(8, 80), rng.randint(80, 400), rng.randint(400, 1500)])
            P = thin_set(M, rng, lam)
            if len(P) < 2:
                continue
            mode = rng.choice(["rand", "centre", "spread", "spread", "zero"])
            x = crt_window(M, P, rng, mode)
            lhs, rhs, S0, S2, SI, E, sigma, tau = analyse(M, x, P)
            n += 1
            if rhs - lhs != E + SI - S0 + S2:
                bad_id += 1
            if lhs > rhs:
                bad_h2 += 1
            sl = rhs - lhs
            if min_slack is None or sl < min_slack[0]:
                min_slack = (sl, M, x, P, mode)
            for key, t in tau.items():
                if sigma.get(key, 0) < t:
                    bad_pair += 1
                    if worst_pair is None or t - sigma.get(key, 0) > worst_pair[0]:
                        worst_pair = (t - sigma.get(key, 0), key, M, x, P, mode)
            for a in P:
                if rhs < sum(M // (a * p) for p in P if p != a):
                    bad_star += 1
        print("%s: %d instances; identity failures %d; H2 failures %d; pair failures %d; star-certificate failures %d"
              % (label, n, bad_id, bad_h2, bad_pair, bad_star))
        print("    smallest RHS-LHS:", min_slack)
        if worst_pair:
            print("    worst pair deficit:", worst_pair)

if __name__ == "__main__":
    main()
