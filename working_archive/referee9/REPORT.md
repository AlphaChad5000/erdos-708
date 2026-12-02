> Note by the coordinating session: the referee agent could not write files outside its scripts, so it returned
> its report as text. The text below is that report, saved unchanged apart from this note.

# Referee report on Part B (Lemmas 9.7–9.9, Proposition 9.10, Theorem C, Remarks, closing paragraphs)

**Bottom line.** I found no fatal error and no counterexample. Every proof in Part B survived a line-by-line re-derivation and every computation agreed with it. The problems are one justification gap in the closing paragraph and several wording points. `log_t2_p23.txt` is empty: I stopped that run (too slow) and it contributes nothing.

## 1. Verdicts

| Item | Verdict | How verified |
|---|---|---|
| Lemma 9.7 | correct | hand + computation |
| Lemma 9.8 | correct | hand + computation |
| Lemma 9.9 | correct | hand + computation |
| Proposition 9.10 | correct (wording: problems 3, 4) | hand + computation |
| Theorem C, case (a) | correct | hand + computation |
| Theorem C, case (b) | correct | hand + computation |
| "In particular Σ 1/p ≤ 1" | correct | hand |
| Remark 1 | arithmetic correct (0.998956; adding 29 gives 1.0334); claims about "9.3" and "Theorem A, whose range it doubles" not checkable from the text | computation |
| Remark 2 | correct | computation |
| Remark 3 | the inequality is correct; the comparison with "Theorem B / condition (S)" is not checkable | hand + computation |
| "What Proposition 9.10 gives in general" | correct with minor repairs (problems 1, 2) | hand + computation |
| "What is still missing" | correct with minor repairs (problem 5); the 9.5 claims and the figure 1.27 are not checkable | computation |

### Hand check, point by point

**Lemma 9.7.**
- For r < q < p and qp | b, r | b/(qp) iff r | b. So q², p² or a cofactor again divisible by q or p make no difference.
- b with t ≥ 2 primes is counted for exactly the t−1 pairs (q₁, q_j). b with t ≤ 1 lies in no I/(qp).
- k is counted in z₁ exactly for the pairs (q₂, q_j), j ≥ 3, which is (t−2)⁺ pairs. u ↔ k = qpu is a bijection onto the multiples of qp up to M.
- Primes of P above M give L = 0, so z₁ = 0, and Z counts honestly.

**Lemma 9.8.**
- [t ≥ 1] = t − (t−1)⁺, and 1 − t + (t−2)⁺ takes the values 1, 0, −1.
- Each N_J(r) − ⌊L/r⌋ is 0 or 1, including for r > L.

**Use of Lemma 9.8 in Proposition 9.10.**
- I ⊂ {1, 2, …}, so I/(qp) never contains 0.
- N(qp) ≥ ⌊M/(qp)⌋ = L always, so a set J of exactly L consecutive positive integers exists whenever L ≥ 1.
- If I/(qp) has exactly L elements, J = I/(qp).
- L < M because qp ≥ 6.
- Z(I/(qp)) ≥ Z(J) because J ⊂ I/(qp).

**Lemma 9.9.**
- Both sides contribute (t−1)(4−t)/2 per k.
- The restriction ω(k) ≥ 1 is essential: t = 0 would give 2 on the right and nothing on the left.
- Pairs with L = 0 contribute 0 to both sides.

**Proposition 9.10.**
- z₀ − z₂ − z₁ = 2z₀ − L and −z₁ = (2z₀ − L) − (z₀ − z₂) are both right.
- A pair with L = 0 has c = Z ≥ 0.
- The empty set is in 𝒫 by the closure property (take q = min P), and Δ(J; ∅) = 0.
- The induction is strong induction on M. For M = 1 the hypothesis is vacuous and the bound is the empty sum.
- s enters only through its total, so any s with the right total is legitimate.

**Theorem C, closure and induction.**
- (a): P_{<q} is empty or keeps p₁ with a smaller sum.
- (b): n_r is unchanged for r < q and λ decreases.

**Theorem C, case (a).**
- The total of s is Σ(t−1)(t−2).
- A unit of s is (k, r) with qpr | k and r > q, so s ≤ Σ_{r>q, r≠p} ⌊L/r⌋, using ⌊⌊M/qp⌋/r⌋ = ⌊M/qpr⌋.
- On 𝒢′ all r > q > L, so s = 0, and d ≤ z₀ ≤ L.
- On 𝒢, n_q = i−1 ≤ L(i−1)/q ≤ L·Σ_{j=2}^{i} 1/p_j. For i = 1 this is the empty sum.
- The two sums combine to L(λ − 1/p₁ − 1/p) ≤ L(1 − 1/p) < L.

**Theorem C, case (b).**
- C(t,2)·2(t−2)/t = (t−1)(t−2).
- Σ_{qp|k}(ω(k)−2) = Σ_{r≠q,p} ⌊L/r⌋, which gives the 2/3 bound.
- n_q ≤ L·n_q/q on 𝒢.
- On 𝒢′, any prime dividing u ≤ L < q is below q, so it is distinct from q and p and lies in P_{<q}. Hence ω(qpu) = 2 + w(u) for every u.
- L − d = z₁ + 2z₂ = Σ min(w, 2).
- 2w/(2+w) is 2/3 ≤ 1 at w = 1 and < 2 for w ≥ 2.

**Conclusion of Theorem C.** Δ ≥ 0 for all M and all windows, then (H_2[P]) by Lemma 9.2, which I re-derived and which is used in the right direction. Σ 1/p ≤ 1 implies (a).

## 2. Problems

1. **Gap, fixable in one line.** Closing paragraph: *"By induction on M, (H_2) holds for all 0/1 weights provided that … z₂(M; P) ≥ z₀(M; P) or the bound of Proposition 9.10 is non-negative"*.
   - The induction in Proposition 9.10 carries Δ ≥ 0, not (H_2). The text never says why the first alternative gives Δ ≥ 0.
   - Corollary 9.1 is the only earlier result of that shape. It gives only (H_2) and is about S₂ (with multiplicity), and S₂ ≥ z₂. Example: P = {2, 3}, M = 4 has S₂ = S₀ = 1 but z₂ = 0 < z₀ = 1.
   - The statement is nevertheless true, by Lemma 9.8 with J = I.
   - Repair: "If z₂(M; P) ≥ z₀(M; P), then by Lemma 9.8 with J = I, Δ(I; P) = Z(I; P) + E₁(I; P) + z₂ − z₀ ≥ 0 for every window of length M, with no induction hypothesis. The induction is on the statement Δ(I; P) ≥ 0, and (H_2) follows by Lemma 9.2."
   - Consequence for "What is still missing": Section 9.5 feeds this induction only if it proves z₂ ≥ z₀ with distinct primes. A proof of S₂ ≥ S₀ is not enough. I could not check 9.5.

2. **Wording.** *"…non-negative for some choice of 𝒢 and s"*.
   - The value of the bound does not depend on s. It equals Σ L_{qp} − Σ_k(ω−1)(ω−2) − Σ_𝒢 n_q − Σ_𝒢′ d.
   - The best split is explicit: put (q, p) in 𝒢 iff n_q ≤ d(q, p).
   - Repair: "or B*(M; P) := Σ_{q<p, L_{qp}≥1} max(−z₁(L_{qp}; P_{<q}), 2z₀(L_{qp}; P_{<q}) − L_{qp} − n_q) ≥ 0", with a note that s only serves to check signs term by term.

3. **Wording.** Proposition 9.10, *"let s(q, p) ≥ 0 be any numbers"*. Non-negativity is never used. Either delete it or say it is not needed.

4. **Wording.** The letter d is used for the divisor in I/d and N(d), and again for d(q, p) = z₀ − z₂. Rename one, for example δ(q, p).

5. **Wording.** *"all primes in a band (a, b] with a ≥ 7 and Σ 1/p between about 1.17 and 1.27"*.
   - The lower end 1.17 is right only for a = 7 (primes from 11; (b) stops at 1.1768).
   - For larger starting primes, (b) reaches further: the last b and its λ are 7907 / 1.190 (from 13), 18503 / 1.2035 (from 17), 38833 / 1.217 (from 19), 76421 / 1.226 (from 23), 136943 / 1.233 (from 29), 354763 / 1.244 (from 37), 1648987 / 1.261 (from 53).
   - Repair: "for a = 7 between about 1.18 and 1.27; the lower end rises with a".
   - The upper end 1.27 depends on Section 9.5 and was not checked.

6. **Wording.** Theorem C is stated for finite P, while Part A allows any set of primes. Add: "For infinite P satisfying (a) or (b) (with convergent λ), apply the theorem to P ∩ [1, M], which satisfies the same condition and gives the same (H_2) for length M."

7. **Wording.** Lemma 9.7's proof starts with "t ≥ 2". Add "numbers with t ≤ 1 lie in no I/(qp) and contribute 0 to both sides".

8. **Not checkable from the text.** "the pair-by-pair inequality of 9.3 fails", "Theorem A, whose range it doubles", "Theorem B", "condition (S)", "Section 9.5 … T₁ − T₂/3 ≥ M". These need the missing sections.

9. **Wording.** The Poisson figure "λ ≤ about 2.5" is the root 2.557 of −λ²/2 + 2λ − 2 + 2e^{−λ}. That expression ignores the Σ_𝒢 n_q and Σ_𝒢′ d costs. Say so.

## 3. Computations

All scripts and logs are in `referee9`. Nowhere did Δ ≥ 0 fail, and nowhere did the bound exceed the true Δ.

**Identities from the definitions (`t1_identities.py`).**
- Lemmas 9.7 and 9.8: 296,010 windows each, exhaustive. This covers all 32 subsets of primes ≤ 11 with every M ≤ 20 and every x mod ∏P, plus 7 further sets with M ≤ 30.
- A further 4,000 random windows with x up to 10^18 and primes up to 400, many above M.
- A further 1,500 windows containing a common multiple of P, some with extra square factors.
- The structure of I/(qp) (N(qp) ≥ L, consecutive, positive) was checked in all of these.
- Lemma 9.9: 38,400 cases (all subsets of primes ≤ 19, M ≤ 150) plus 4,000 random.
- Violations: 0.

**Exhaustive over every window position (`t2_exhaustive.py`).**

| Run | Sets | (P, M) cases | Windows | Per-pair checks |
|---|---|---|---|---|
| all subsets of primes ≤ 19, M ≤ 300 | 255 | 76,500 | 10,450,943,700 | 537,600 |
| sets from primes ≤ 41 with product ≤ 200,000, M ≤ 120 | 1,527 | 183,240 | 8,854,829,400 | 1,227,240 |

- Δ_min ≥ 0 in every case.
- The bound of Proposition 9.10, with 𝒢 = {L ≥ q} and with the best split, never exceeded Δ_min.
- The per-pair inequality min_x c(q, p) ≥ max(−z₁, 2z₀ − L − n_q) had 0 violations. It held with equality in 493,444 and 1,207,550 of the checks respectively.
- Lemma 9.7 held pointwise and as an identity of constants for every set.
- Limitation: every set whose window positions can be enumerated satisfies (a). The smallest product of a set violating (a) is about 6.5·10⁹.

**Smallest Δ relative to the two sums.**
- Exhaustive, among cases with T(M) = Σ_k(ω−2)⁺ > 0: smallest Δ_min / (min window sum) is 0.7235, at P = primes ≤ 19, M = 286 (Δ_min 123, window sum 170, T 47).
- In a sub-run (`t2b_extra.py`, 47,600 cases): Δ_min = 0 occurred 5,908 times, always with T(M) = 0. The smallest Δ_min with T > 0 was 8 (P = {2, 3, 5}, M = 30, window sum 9, T 1).

**Term-by-term claims of Theorem C (`t3_terms.py`, `t3b_defcheck.py`, `t3c_boundary.py`).**

| Family | Sets | Range of M | (a) / (b) / neither | Negative term under its hypothesis |
|---|---|---|---|---|
| all subsets of primes ≤ 43 | 16,383 | every M ≤ 6,000 | 16,243 / 13,451 / 140 | 0 |
| bands of consecutive primes | 168 | every M ≤ 300,000 | 107 / 115 / 34 | 0 |
| random sets from primes ≤ 1500 | 2,982 | every M ≤ 60,000 | 2,413 / 2,156 / 565 | 0 |

- The totals of both s functions equal Σ(t−1)(t−2) for every M in all runs.
- The smallest 𝒢-term found was 2 under (a) and 1 under (b); the smallest 𝒢′-term was 0.
- Definition-level recomputation with exact fractions, 30,810 random (P, M): 488,278 terms under (a) and 328,932 under (b), none negative. Both intermediate upper bounds for s always held, and s = 0 on 𝒢′ under (a).
- Exactly at the boundary, every M ≤ 10⁶: primes 2..23, 3..107, 5..337, 7..853, 11..1621 for (a), and 3..31, 5..233, 7..983, 11..3251, 13..7907 for (b). No negative term.
- Outside the hypotheses, terms do go negative:
  - (a) violated: earliest at M = 930 (pair (2, 5), L = 93, term −1; a random 211-prime set with λ = 2.17). For all primes ≤ 43, earliest at M = 2046 (pair (2, 11), L = 93, term −1).
  - (b) violated: earliest at M = 2873 (P = primes ≤ 17, pair (13, 17), L = 13, term −1/3).
  - One prime past the boundary, no term is negative up to M = 10⁶.

**Dichotomy of the closing paragraph (`t3_terms.py`, `t5_dichotomy_large.py`).**
- I searched for (M, P) with z₂ < z₀ and a negative bound, for 𝒢 = {L ≥ q} and for the best split. None found, in all three families of the table above.
- In the 168 bands the bound with 𝒢 = {L ≥ q} was non-negative for every M ≤ 300,000, including the 34 sets satisfying neither condition.
- Larger M, bands starting at 11, 13, 17, 19, 23 with λ from 1.10 to 1.35: 29 sets at 325 sampled M up to 3·10⁷, and 13 sets at 275 sampled M up to 3·10⁸. No failure; the bound was negative at no sample.
- For the sets outside Theorem C (λ ≥ 1.18), z₂ < z₀ occurred only at small M (< 5·10⁴).
- z₂ < z₀ at large M occurred only for λ ≤ 1.146 sets, all covered by (b), with bound/M about 0.22. Example: primes 11..1753 from M ≈ 1.06·10⁶ on.
- The sampled evaluator was validated against the full one.

**Adversarial windows (`t4_search.py`).**
- Coordinate descent over residues minimising Σ_b(ω−1)⁺, with CRT reconstruction of x and re-evaluation; direct big-integer recomputation where affordable.
- 68 targets: boundary sets of (a) and (b), sets outside Theorem C (primes ≤ 29, ≤ 47, 3..127, 3..277, 5..2741, 7..2161, 11..3911, 11..7159, 13..8681) and 18 random sets, with M up to 300,000.
- No Δ < 0. Δ_found ≥ bound in all 68.
- Smallest Δ/F was 0.622 (primes 3..277, M = 50,000: F = 34,530, T = 13,058).
- The bound is fairly sharp: primes ≤ 23, M = 30,030 has Δ_found = 14,000 against a best-split bound of 12,899.
- The search is weak: on two random targets it did not even beat the window [1, M].
- "Small primes cover the cofactors" is the same objective applied to (J; P_{<q}), since Δ = Z + E₁ + z₂ − z₀. I tested it only through the exhaustive per-pair minima, not separately at large scale.

**Remarks (`t6_remarks.py`).**
- Σ_{3≤p≤23} 1/p = 0.998956.
- max(π(q) − 5)/q = 25/113 = 0.22124 at q = 113, checked to 2·10⁶. That gives (b) for λ ≤ 1.168, so "1.16" is safe.
- Consecutive primes from 11: (b) holds up to 3251 (exact arithmetic: λ = 1.176831, maximum left side 0.999893 at q = 113) and fails at 3253 (1.000098).
- Poisson thresholds: 1.14619 and 2.5569.
- Remark 3 identity z₀ − z₂ = L − Σ⌊L/r⌋ + Σ(ω−2)⁺: 20,000 random checks, 0 failures.

## 4. Not checked

- Anything depending on the missing sections: 9.3, Theorem A, Theorem B, condition (S), Section 9.5, and the figure 1.27.
- Part A's numerical claim in Corollary 9.1 about {2, 3, 5}. I re-derived only Lemmas 9.1 and 9.2 by hand.
- The dichotomy itself remains unproven. My evidence is finite: all M only up to 6·10³ – 3·10⁵ depending on the family, sampled M up to 3·10⁸ for 13 bands, and no structured non-band families beyond random sampling.
- Δ ≥ 0 outside Theorem C was tested only heuristically at scale, and with a weak local search.
- Weights strictly between 0 and 1.
- The Poisson-model statements, beyond the two closed-form roots.
