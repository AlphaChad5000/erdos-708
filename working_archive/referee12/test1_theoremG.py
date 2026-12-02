"""Test 1: Theorem G, step by step, in exact integer arithmetic.

Weights are z_q = a_q / D with integers 0 <= a_q <= D, so every quantity is an
integer after multiplying by D.  For each instance (M, window I, weights):
  - the three-term inequality of the theorem;
  - Step 1: the telescoping identity for every n in I and every n <= M (both forms);
  - Step 2: the identity for X = {1..M} and X = I, and the shape of X/p^j;
  - Step 3: for every (p, j) with L = floor(M/p^j) >= 1 and every choice of J
    (L consecutive elements of I/p^j): does the injection of (M) exist (maximum
    matching), and does the inequality of Step 3 hold;
  - Step 4: the sum of the right sides of Step 3 equals the middle term exactly,
    and exactly one pair (p, j) is left out for each k >= 2;
  - the remark after the proof.
Usage: python test1_theoremG.py [seconds] [seed]
"""
from __future__ import annotations

import math
import random
import sys
import time

from common import Pplus, factor, kuhn, primes_upto, smooth_part, sources

BUDGET = float(sys.argv[1]) if len(sys.argv) > 1 else 200.0
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 12345
rng = random.Random(SEED)

PR = primes_upto(400)


def ell(S: int, Z: int, D: int) -> int:
    """D * l(s, z) for s = S/D, z = Z/D."""
    return max(S + Z - D, 0) - max(S - D, 0)


class Weights:
    """Lazy integer weights a_q in [0, D] for every prime q."""

    def __init__(self, D: int, mode: str, r: random.Random, M: int = 0):
        self.D = D
        self.mode = mode
        self.r = r
        # primes above M only help the left side of the theorem, so the hard
        # instances have weight 0 there; do that in 60% of the instances
        self.zero_above = M if r.random() < 0.6 else 0
        self.cut = r.choice([2, 3, 5, 7, 11, 13, 29])
        self.tab: dict[int, int] = {}

    def a(self, q: int) -> int:
        v = self.tab.get(q)
        if v is None:
            D, m, r = self.D, self.mode, self.r
            if self.zero_above and q > self.zero_above:
                v = 0
            elif m == "uniform":
                v = r.randint(0, D)
            elif m == "binary":
                v = r.choice([0, D])
            elif m == "ones":
                v = D
            elif m == "sparse":
                v = r.randint(0, D) if r.random() < 0.25 else 0
            elif m == "smallheavy":
                v = D if q <= self.cut else r.randint(0, D)
            elif m == "largeheavy":
                v = r.choice([0, 0, 1 if D > 1 else 0]) if q <= self.cut else D
            elif m == "smallzero":
                v = 0 if q <= self.cut else r.randint(0, D)
            elif m == "nearone":
                v = r.choice([D, D, max(D - 1, 0)])
            else:
                raise ValueError(m)
            self.tab[q] = v
        return v

    def w(self, n: int) -> int:
        return sum(self.a(q) * e for q, e in factor(n))

    def w_lt(self, n: int, p: int) -> int:
        return sum(self.a(q) * e for q, e in factor(n) if q < p)


MODES = ["uniform", "binary", "ones", "sparse", "smallheavy", "largeheavy", "smallzero", "nearone"]
DS = [1, 1, 2, 3, 4, 5, 6, 12, 60]

stats = dict(
    geometries=0,
    instances=0,
    step1_checks=0,
    step2_checks=0,
    step3_pairs=0,
    step3_pairs_with_sources=0,
    step3_J_instances=0,
    step3_J_with_sources=0,
    M_failures=0,
    step3_fail_with_injection=0,
    step3_fail_without_injection=0,
    step3_weight_checks=0,
    step4_checks=0,
    leftout_checks=0,
    three_term_fail=0,
    identity_fail=0,
    longer_windows=0,
    remark_checks=0,
    ctl_hinge1_violations=0,
    instances_zero_above_M=0,
    ctl_short_J=0,
    ctl_short_no_injection=0,
    ctl_short_ineq_fails=0,
    ctl_short_ineq_fails_with_injection=0,
)
problems: list[str] = []
M_fail_examples: list[tuple] = []


def note(msg: str) -> None:
    if len(problems) < 50:
        problems.append(msg)


def random_geometry():
    r = rng.random()
    if r < 0.30:
        M = rng.randint(1, 12)
    elif r < 0.80:
        M = rng.randint(13, 60)
    else:
        M = rng.randint(61, 140)
    r = rng.random()
    if r < 0.12:
        a = 0
    elif r < 0.35:
        a = rng.randint(1, max(1, M))
    elif r < 0.55:
        a = rng.randint(1, 1000)
    elif r < 0.75:
        a = rng.randint(1000, 10**6)
    else:
        # windows placed relative to a highly divisible number
        K = math.lcm(*range(1, rng.randint(4, 13)))
        t = rng.randint(1, max(1, 10**6 // K))
        a = max(0, t * K + rng.randint(-M - 2, 2))
    return M, a


def geometry_data(M: int, a: int):
    """Everything that does not depend on the weights."""
    I = list(range(a + 1, a + M + 1))
    g = {}
    # Step 2 sets, literally from the definition X/p^j = {n/p^j : n in X, p^j | n}
    prs_I = sorted({q for b in I for q, _ in factor(b)})
    prs_M = [q for q in PR if q <= M]
    I_div = {}
    for p in prs_I:
        j = 1
        while True:
            pj = p**j
            s = [b // pj for b in I if b % pj == 0]
            if not s:
                break
            I_div[(p, j)] = s
            j += 1
    X_div = {}
    for p in prs_M:
        j = 1
        while p**j <= M:
            pj = p**j
            s = [n // pj for n in range(1, M + 1) if n % pj == 0]
            X_div[(p, j)] = s
            L = M // pj
            if s != list(range(1, L + 1)):
                note(f"Step2 shape: X/p^j != [1..L] for M={M} p={p} j={j}")
                stats["identity_fail"] += 1
            c = I_div.get((p, j), [])
            bad_shape = (not c) or len(c) < L or c != list(range(c[0], c[0] + len(c))) or c[0] < 1
            if bad_shape:
                note(f"Step2 shape: I/p^j not >= L consecutive, M={M} a={a} p={p} j={j}")
                stats["identity_fail"] += 1
            if len(c) > L:
                stats["longer_windows"] += 1
            j += 1
    # Step 3 matchings
    step3 = []
    for (p, j), _ in X_div.items():
        L = M // p**j
        C = I_div.get((p, j), [])
        S = sources(L, p)
        stats["step3_pairs"] += 1
        if S:
            stats["step3_pairs_with_sources"] += 1
        Js = []
        for t in range(len(C) - L + 1):
            J = C[t : t + L]
            stats["step3_J_instances"] += 1
            if S:
                stats["step3_J_with_sources"] += 1
                adj = {u: [b for b in J if b % smooth_part(u, p) == 0] for u in S}
                phi = kuhn(adj, S)
                ok = len(phi) == len(S)
                if ok:
                    # verify the map from the definition
                    assert len(set(phi.values())) == len(S)
                    assert all(phi[u] in J and phi[u] % smooth_part(u, p) == 0 for u in S)
                else:
                    stats["M_failures"] += 1
                    if len(M_fail_examples) < 20:
                        M_fail_examples.append((p, L, J[0], J[-1], M, a, j))
            else:
                phi, ok = {}, True
            Js.append((J, phi, ok))
        ctl = None
        if S and C:
            Jc = C[(L + 2) // 3 : L]  # control: a window that is too short
            adjc = {u: [b for b in Jc if b % smooth_part(u, p) == 0] for u in S}
            ctl = (Jc, len(kuhn(adjc, S)) == len(S))
        step3.append((p, j, L, C, S, Js, ctl))
    # Step 4 combinatorics: which (p, j) with p^j | k have P+(k/p^j) < p
    for k in range(1, M + 1):
        left_out = [
            (p, j) for p, e in factor(k) for j in range(1, e + 1) if Pplus(k // p**j) < p
        ]
        if k == 1:
            want = []
        else:
            P = Pplus(k)
            want = [(P, dict(factor(k))[P])]
        stats["leftout_checks"] += 1
        if left_out != want:
            note(f"Step4: left-out pairs for k={k} are {left_out}, expected {want}")
            stats["identity_fail"] += 1
    g.update(I=I, I_div=I_div, X_div=X_div, step3=step3)
    return g


def run_weights(M: int, a: int, g, W: Weights):
    D = W.D
    I = g["I"]
    stats["instances"] += 1
    A = sum(max(W.w(b) - D, 0) for b in I)
    B = sum(max(W.w(k) - W.a(Pplus(k)) - D, 0) for k in range(2, M + 1))
    C = sum(max(W.w(k) - 2 * D, 0) for k in range(1, M + 1))
    if not (A >= B >= C):
        stats["three_term_fail"] += 1
        note(f"THREE-TERM FAILS M={M} a={a} D={D} mode={W.mode} A={A} B={B} C={C}")

    # negative control: the false statement with hinge 1 on both sides
    if A < sum(max(W.w(k) - D, 0) for k in range(1, M + 1)):
        stats["ctl_hinge1_violations"] += 1

    # Step 1, both forms, for every n in I and every n <= M
    for n in list(I) + list(range(1, M + 1)):
        f = factor(n)
        rs = [q for q, e in f for _ in range(e)]
        sig = 0
        tot = 0
        for r_ in rs:
            z = W.a(r_)
            val = ell(sig, z, D)
            if not (0 <= val <= z):
                note(f"l out of [0,z] n={n}")
                stats["identity_fail"] += 1
            tot += val
            sig += z
        tot2 = 0
        for q, e in f:
            for j in range(1, e + 1):
                tot2 += ell(W.w_lt(n, q) + (j - 1) * W.a(q), W.a(q), D)
        stats["step1_checks"] += 1
        if not (tot == tot2 == max(W.w(n) - D, 0)):
            stats["identity_fail"] += 1
            note(f"Step1 identity fails n={n} D={D}")

    # Step 2 for X = I and X = {1..M}
    for X, div in ((I, g["I_div"]), (list(range(1, M + 1)), g["X_div"])):
        lhs = sum(max(W.w(n) - D, 0) for n in X)
        rhs = 0
        for (p, j), cs in div.items():
            zp = W.a(p)
            rhs += sum(ell(W.w_lt(c, p) + (j - 1) * zp, zp, D) for c in cs)
        stats["step2_checks"] += 1
        if lhs != rhs:
            stats["identity_fail"] += 1
            note(f"Step2 identity fails M={M} a={a} D={D}")

    # Step 3 and Step 4
    sum_rhs3 = 0
    sum_rhs3_pos = 0
    sum_lhs3 = 0
    for p, j, L, Cset, S, Js, ctl in g["step3"]:
        zp = W.a(p)
        term = lambda c: ell(W.w_lt(c, p) + (j - 1) * zp, zp, D)
        lhs3 = sum(term(c) for c in Cset)
        rhs3 = sum(term(u) for u in S)
        sum_rhs3 += rhs3
        sum_lhs3 += lhs3
        if zp > 0:
            sum_rhs3_pos += rhs3
        stats["step3_weight_checks"] += 1
        any_inj = False
        for J, phi, ok in Js:
            lhsJ = sum(term(c) for c in J)
            if ok:
                any_inj = True
                # the chain of the proof, term by term
                for u in S:
                    b = phi[u]
                    if W.w_lt(b, p) < W.w_lt(u, p) or term(b) < term(u):
                        stats["step3_fail_with_injection"] += 1
                        note(f"Step3 termwise fails p={p} j={j} u={u} b={b}")
                if lhsJ < rhs3:
                    stats["step3_fail_with_injection"] += 1
                    note(f"STEP 3 FAILS WITH INJECTION M={M} a={a} p={p} j={j} D={D}")
            else:
                if lhsJ < rhs3:
                    stats["step3_fail_without_injection"] += 1
        if ctl is not None:
            # negative control: the same inequality with a target window that is too short
            Jc, okc = ctl
            stats["ctl_short_J"] += 1
            bad = sum(term(c) for c in Jc) < rhs3
            if not okc:
                stats["ctl_short_no_injection"] += 1
            if bad:
                stats["ctl_short_ineq_fails"] += 1
                if okc:
                    stats["ctl_short_ineq_fails_with_injection"] += 1
                    note(f"CONTROL: inequality fails although injection exists p={p} j={j} M={M} a={a}")
        if any_inj and lhs3 < rhs3:
            stats["step3_fail_with_injection"] += 1
            note(f"STEP 3 (full I/p^j) FAILS WITH INJECTION M={M} a={a} p={p} j={j}")
    stats["step4_checks"] += 1
    if sum_rhs3 != B or sum_rhs3_pos != B:
        stats["identity_fail"] += 1
        note(f"Step4 identity fails M={M} a={a} D={D}: {sum_rhs3} {sum_rhs3_pos} {B}")
    # the terms of I that are dropped are >= 0: A - sum_lhs3 is their sum
    if A - sum_lhs3 < 0:
        stats["identity_fail"] += 1
        note("dropped terms negative")

    # Remark after the proof
    low = 0
    for k in range(2, M + 1):
        wk = W.w(k)
        zP = W.a(Pplus(k))
        h1 = max(wk - D, 0)
        left = h1 - max(wk - zP - D, 0)  # the term left out
        if left != min(zP, h1):
            stats["identity_fail"] += 1
            note(f"remark: left-out term != min(z_P,(w-1)+) at k={k}")
        t = min(D, h1) - min(zP, h1)
        if t < 0:
            stats["identity_fail"] += 1
            note("remark: negative summand")
        low += t
    stats["remark_checks"] += 1
    if B - C != low:
        stats["identity_fail"] += 1
        note(f"remark: B - C != sum of summands, M={M} a={a}")
    if A - C < low:
        stats["identity_fail"] += 1
        note(f"remark: Delta < bound M={M} a={a}")


def main():
    t0 = time.time()
    # deterministic small sweep first: every M <= 24 and every start a <= 40
    todo = [(M, a) for M in range(1, 25) for a in range(0, 41)]
    idx = 0
    while time.time() - t0 < BUDGET:
        if idx < len(todo):
            M, a = todo[idx]
            idx += 1
        else:
            M, a = random_geometry()
        g = geometry_data(M, a)
        stats["geometries"] += 1
        for _ in range(3):
            W = Weights(rng.choice(DS), rng.choice(MODES), rng, M)
            stats["instances_zero_above_M"] += 1 if W.zero_above else 0
            run_weights(M, a, g, W)
    print(f"seed {SEED}, budget {BUDGET:.0f} s, elapsed {time.time() - t0:.1f} s")
    print(f"deterministic sweep M<=24, a<=40 finished: {idx >= len(todo)}")
    for k, v in stats.items():
        print(f"{k:32s} {v}")
    print("problems:", len(problems))
    for m in problems:
        print("  ", m)
    print("(M) failures seen:", stats["M_failures"])
    for ex in M_fail_examples:
        print("   (p, L, J_first, J_last, M, a, j) =", ex)


if __name__ == "__main__":
    main()
