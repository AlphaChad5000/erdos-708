*Saved by the coordinating session from the referee's final message, unchanged apart from this note. The referee's own attempt to write this file was refused by the tool harness ("subagents should return findings as text"), so it returned the report as text. Scripts and logs in this folder are the referee's own.*

# Referee report on Part C (Section 9)

**Bottom line.** I found no fatal error and no mathematical gap in any numbered statement of Part C. Every theorem, lemma and corollary was re-derived by hand and survived the computations. The defects are in the commentary: four places claim more than the theorems give (problems 1 to 4), plus wording repairs (problems 5 to 7) and one sharpening (problem 8).

## 1. Verdicts

| Item | Verdict | How verified |
|---|---|---|
| Theorem R′ (Steps 1, 2′, 3′) | correct (wording only: problems 5, 6) | by hand; Steps 2′, 3′ also by computation; Step 1 (LP) by hand only |
| Consequence 1 (Theorem R sharpened) | correct | by hand; arithmetic of (2) also by computation |
| Consequence 2 (Corollary R′) | correct with minor repairs (problem 5) | by hand; computation |
| Consequence 3 (c = 97/10, "about (1 + 8.7θ)n", "(1 + o(1))n") | correct with minor repairs (problems 1, 2) | by hand; size of Y by computation |
| Closing paragraph of 9.1 | overstated (problem 3) | by hand |
| Lemma 9.1 | correct | by hand; exact on 162,834 instances |
| Corollary 9.1 and its remark | correct; the remark holds for every M ≥ 4 | by hand (density) and computation |
| Lemma 9.2 | correct | by hand; 162,834 instances |
| Lemma 9.3 | correct | by hand; 162,834 instances |
| Lemma 9.4 (i), (ii) | correct | by hand; exhaustive |
| Theorem A and the remark after it | correct | by hand; exhaustive for thin sets inside primes ≤ 23 |
| Lemma 9.5 and the forest sentence | correct | by hand (short proof in 3.6); 162,834 instances, 1,466,241 trees |
| Section 9.3 | bullets 1 to 3 correct as far as checkable; bullet 4 overstated (problem 4) | by hand; pair failure confirmed by explicit example |

## 2. Problems found

### Problem 1. Quantifier in "(1 + o(1))n". Severity: wording (false under the most literal reading).
> "In particular g(A, x) ≤ (2 + o(1))n for every family of sets in which only o(n) elements have all prime factors ≤ (1 + o(1))n."

- **Why:** Corollary R′ counts elements with all prime factors below Y, and Y ≥ n + π(Y − 1) > n + n/ln n even for θ = 0. A threshold n(1 + η_n) with arbitrary η_n → 0 (say η_n = 0) is not covered: every element could have its largest prime in (n(1 + η_n), Y), and then S = A.
- **What does follow:** fix ε > 0 and let δ_n·n elements have all prime factors ≤ (1 + ε)n, with δ_n → 0. Take θ = δ_n. Then Y < (1 + 8.7δ_n)n + 1 + π(Y), so Y ≤ (1 + ε)n for large n, and Corollary R′ gives (2 + 7.7δ_n)n + π(Y − 1).
- **Repair text:** "In particular, for every fixed ε > 0, g(A, x) ≤ (2 + o(1))n for every family of sets in which only o(n) elements have all prime factors ≤ (1 + ε)n."

### Problem 2. "below about (1 + 8.7θ)n". Severity: wording.
> "if at most θn elements of A have all prime factors below about (1 + 8.7θ)n, then g(A, x) ≤ (2 + 7.7θ)n + O(n / log n)."

- **Why:** the threshold needed is Y = (1 + 8.7θ)n + π(Y − 1), which is larger, and the hypothesis gets stronger as the threshold grows.
- **Computed Y / ((1 + 8.7θ)n) at θ = 0:** 1.31 (n = 100), 1.196 (10³), 1.137 (10⁴), 1.105 (10⁵), 1.085 (10⁶). At n = 10⁶, θ = 1 it is 1.071. The excess decays only like 1/ln n.
- **Repair text:** "… have all prime factors below Y, the least integer with Y − π(Y − 1) ≥ (1 + 8.7θ)n; here Y = (1 + 8.7θ)n(1 + O(1/log n)) …".

### Problem 3. "whatever the rest of the set looks like". Severity: wording, but it misstates what is proved.
> "Elements with a larger prime factor cost two window elements each, whatever the rest of the set looks like."

- **Why:** condition (2) couples T to S through the term cs. Independently of the rest of the set, "two each" is proved only above Y ≈ cn (Consequence 1), not above ≈ n.
- **Example:** n/2 elements with all prime factors below n/100, and n/2 elements with largest prime in (n, 2n). Condition (2) fails for every Y ≤ 2n:
  - if Y ≤ n/100, some element of T has p < n/100 but |T_{≤p}| of order n;
  - if n/100 < Y ≤ 2n, then s ≥ n/2 and (2) demands p ≥ 4.85n.

  So Y > 2n, S = A, and the bound is about 9.7n, not 9.7·(n/2) + 2·(n/2).
- **Repair text:** "Elements whose largest prime factor is at least Y cost two window elements each, where Y ≈ (1 + (c − 1)θ)n depends on the proportion θ of Y-smooth elements; for Y ≈ cn this holds whatever the rest of the set looks like."
- The opening line of 9.1 ("the price c is only paid for the elements below it") needs the same caveat.

### Problem 4. "prime factors are at most about s" (9.3, last bullet). Severity: wording / overstated reduction.
> "the fractional cover bound (2 + o(1))s for sets of s integers all of whose prime factors are at most about s."

Theorem R′ does not reduce the question to that. Two corrections:

- **(a) Window.** The cover is needed in a window of length max A, which can be much longer than max S, at any position.
- **(b) Range of primes.** It must be "below about 2s", not "about s".
  - Example: n/2 elements with all prime factors below n/100, and n/2 elements with largest primes spread over [1.2n, 1.4n]. Even with |B_S| ≈ 2s, any Y ≤ 1.2n fails: the top element needs p ≥ n + s, so s ≤ 0.4n, and then 0.1n smooth elements land in T needing p ≥ 0.8n. So Y > 1.2n, and S has primes above 1.2n with s ≤ n.
  - What the reduction does give: fix C > 2 and let Y be the largest y with #{a : P⁺(a) < y} ≥ y/C. Then s ≥ Y/C, and for p ≥ Y, |B_S| + |T_{≤p}| < (2 + o(1))(p + 1)/C ≤ p, so Steps 2′ and 3′ apply.
- **Repair text:** "… the fractional cover bound (2 + o(1))s, in every window of length at least their maximum, for sets of s integers all of whose prime factors are below Cs, for some fixed C > 2."

### Problem 5. Corollary R′ does not restate c ≥ 2. Severity: wording.
> "**Corollary R′.** Assume (H_c). Let 0 ≤ θ ≤ 1 …"

The step 2n + (c − 2)s ≤ (2 + (c − 2)θ)n uses c ≥ 2. Repair: "Let c ≥ 2 and assume (H_c)." Theorem R′ itself never uses c ≥ 2.

### Problem 6. Small points in the proof of Theorem R′. Severity: wording.
- > "By (2) and the bound on |B_S| this is less than p_i"

  For S = ∅ the bound is |B_S| = 0 = cs; say so, since the displayed bound is stated only for S ≠ ∅.
- What Steps 2′ and 3′ actually use is p ≥ |B_S| + |T_{≤p}|. Computation shows this is sharp for the construction: missed by exactly 1, the greedy step can get stuck.
- > "an element only has to avoid the elements chosen for numbers with a smaller largest prime factor"

  It must avoid B_S and the γ's of all earlier elements, including those with the same largest prime. Repair: "… avoid B_S and the elements chosen for numbers earlier in the list (largest prime factor smaller or equal)."
- Optional sharpening: |B| ≤ |B_S| + 2t − #{primes in T}.

### Problem 7. "two or more prime factors in P". Severity: wording.
> "minus the number of k ≤ M with two or more prime factors in P"

S₂ counts Ω_P(k) ≥ 2; add "counted with multiplicity".

### Problem 8. Corollary 9.1's remark can be made exact. Severity: none.
> "For P the set of all primes up to some bound y ≥ 5 and M large this is the case"

- True. For every y ≥ 5, S₂ ≥ S₀ holds for every M ≥ 4 and fails for M = 1, 2, 3.
- Computed for all primes y ≤ 60000 and M ≤ 60000. Beyond that, monotonicity in P reduces to {2, 3, 5}, where S₀ ≤ 4M/15 + 8 and S₂ ≥ 412·⌊M/900⌋.
- So every P ⊇ {2, 3, 5} is thick for M ≥ 4.
- Also true for y = 3 once M ≥ 8 (fails exactly at M = 1, 2, 3, 5, 7). False for y = 2.

### Observations (not errors)
- **Theorem A's hypothesis is far from necessary for the pair inequality.** Inside primes ≤ 23, among 466 sets with at least three primes and 2815 pairs with a prime between, σ < τ is possible (L ≤ 150) for exactly one set: all nine primes, Σ 1/p ≈ 1.499. The loss is the "+1 per prime below q" in Lemma 9.4 (i).
- **Explicit pair failures for 9.3, bullet 2**, all with P = {2, 3, 5, 7, 11, 13, 17, 19, 23}:

  | (q, p) | M | x | σ | τ | slack of (H_2[P]) in that window |
  |---|---|---|---|---|---|
  | (11, 23) | 4807 | 50347 | 2 | 3 | 2850 |
  | (13, 23) | 5681 | 59501 | 1 | 2 | 3368 |
  | (17, 23) | 7429 | 3690649 | 0 | 1 | 4406 |

## 3. Hand check

### 3.1 Theorem R′
- **Step 1 is usable unchanged.** It uses only: S ⊆ [2, M] distinct, window length M, primes of S below Y, and (H_c) with m = M. It does not use Y − π(Y − 1) ≥ cn or c ≥ 2. It gives |B_S| < cs + |𝒫| ≤ cs + π(Y − 1), strictly, also for an integral vertex. I re-derived the dual, the reduction to z_p ≤ 1 and the vertex count.
- **Step 2′.** There are at least ⌊M/m_i⌋ ≥ p_i multiples; at most |B_S| + (i − 1) are excluded; and i ≤ |T_{≤p_i}| whatever the order among ties.
  - S ≠ ∅: excluded < p_i − 1.
  - S = ∅: excluded ≤ p_i − π(Y − 1) − 1.
  - m_i = 1 needs no γ. Non-strict (2) suffices.
- **Step 3′.** The demand at q ≥ Y is right, since v_q(a) = v_q(m_a) + [P⁺(a) = q] on T and 0 on S.
  - Reservations sit on distinct elements γ(a), so reserved units are distinct.
  - Total units ≥ v_q(M!) ≥ demand, so at least |T_q| are unreserved.
  - Reserved and chosen units are distinct pairs on elements of B, so nothing is double-counted.
  - Elements of B_S can only host chosen units; different primes on one element are counted separately.
  - For q′ < Y, v_{q′}(a) = v_{q′}(m_a) on T, and B_S, Γ are disjoint.
- **Size.** |B| ≤ |B_S| + t + Σ_q |T_q| = |B_S| + 2t.

### 3.2 Consequences
- (1): |T_{≤p}| ≤ n − s; cs + n − s ≤ cn; cn + π(Y − 1) ≤ Y ≤ p. Strict also for s = 0, since π(Y − 1) ≥ 1.
- (2): Y exists (Y − π(Y − 1) is nondecreasing and unbounded); n + (c − 1)s ≤ (1 + (c − 1)θ)n.
- (3): c − 1 = 8.7, c − 2 = 7.7; π(Y − 1) = O(n/log n) uniformly in θ.

### 3.3 Lemma 9.1 and Corollary 9.1
- ε_d ∈ {0, 1}. The two Ω sums differ by E, including powers p^j > M and primes of P above M.
- Both indicator identities hold for t = 0, 1, ≥ 2.
- Left side = E − (M − S(I)) + 2S₂ + S₁ = E + S(I) − S₀ + S₂. P may be infinite.
- Corollary 9.1 is immediate.

### 3.4 Lemmas 9.2 and 9.3
- The expression for S(I), and M − S₀ + S₂ = Σ min(Ω_P, 2), are correct.
- E − E₁ = Σ_{j ≥ 2} ε_{p^j} ≥ 0.
- ω − min(Ω, 2) ≤ (ω − 2)⁺ checked in the three cases ω ≥ 2, ω = 1, ω = 0.
- Lemma 9.3: b is counted t − 1 times; k is counted in τ(q₁, q_l) exactly for l ≥ 3.

### 3.5 Lemma 9.4 and Theorem A
- (i): r | qpj iff r | j; a run of L integers has at most ⌊L/r⌋ + 1 multiples of r. Fine for L = 0 and for q the least prime.
- (ii): k = qpu with u ≤ L and r | u.
- Theorem A: if no r between q and p is ≤ L, then τ = 0. Otherwise L ≥ q + 1 (L ≥ 3 if q = 2).
  - Primes below odd q number at most (q − 1)/2 ≤ (L − 2)/2; for q = 2, zero.
  - The chain gives σ − τ ≥ L/2 + 1 − L/2 = 1.
  - Nothing depends on M or x, so (H_2[P]) follows for all M and all windows via Lemmas 9.3 and 9.2.
- The remark after Theorem A is correct.

### 3.6 Lemma 9.5 and forests
- Each link of the chain is correct, and (ω − 1) − (ω − 2)⁺ = [ω ≥ 2] for ω ≥ 1.
- A forest induces at most ω_P(b) − 1 edges on the primes of b, which gives the general bound.
- "Star at the smallest prime p₁ is best": root each tree at its smallest vertex. Each edge is (child c, parent), children are distinct and never p₁, and ⌊M/(c·parent)⌋ ≤ ⌊M/(c·p₁)⌋.

### 3.7 Section 9.3
- Bullet 1: the Poisson condition is right, with root λ = 1.1462. The exact density condition is ∏(1 − 1/p)·(2 + Σ 1/p) ≤ 1, weaker when small primes are present.
- Bullet 2: the cofactor descriptions of σ, τ are right, and σ < τ is confirmed.
- Bullet 3: correct (Jensen helps on the left, hurts on the right).
- Bullet 4: problem 4.

## 4. Computations

**Check 1, `check1_identities.py` → `log1_identities.txt`.** 162,834 instances (P, M, x), exact arithmetic, raw definitions.
- Coverage: all subsets of {2, …, 13} × M ≤ 40 × 18 positions; then random P inside primes < 200, M ≤ 400, x up to 10¹⁵. 60,522 instances had a prime of P above M, 52,747 had x > 10⁶, 19,041 had x ≤ 2.
- Lemma 9.1 exact in all; ε_d ∉ {0, 1} never.
- Lemmas 9.2, 9.3, 9.4 (1,085,840 pairs) and 9.5 (every anchor, every link): 0 failures.
- 1,466,241 spanning trees: the bound is valid and never beats the star at the smallest prime.

**Check 2, `check2_theoremA.py`.**
- **A1 (`log2_A1.txt`).** All 109 thin sets inside primes ≤ 23 with ∏P ≤ 300,000, every M ≤ 8000, every x mod ∏P.
  - 3,192,000 (P, M, pair) checks, 964,680 with τ > 0; 14,704,424,000 windows.
  - 0 violations of σ ≥ τ, 9.4 (i), 9.4 (ii), the ω-form of (H_2[P]), or the Lemma 9.5 chain.
  - Smallest σ − τ when τ > 0: 6 (the proof promises ≥ 1).
- **A2 (`log2_A2.txt`).** All 119 thin sets with ≥ 2 primes inside primes ≤ 23 (largest product 7,436,429), every x modulo q·p·∏_{r<q} r, M = L·qp and L·qp + qp − 1 for L ≤ 60.
  - 60,984 checks, 22,040 with τ > 0; 1,867,406,794 window classes; 0 violations.
- **B (`log2_B.txt`).** The non-thin search in Observations; each failure confirmed on the raw window. No failing pair in a thin set or under the remark's weaker condition.
- **C (`log2_C.txt`).** 1,946 adversarial windows for thin sets with primes up to 199 and M up to 3·10⁶.
  - Window types: at 0; common multiple in the middle; residues chosen to avoid coincidences; residues chosen so small primes cover the cofactor block.
  - 0 violations; smallest σ − τ with τ > 0: 6; smallest ω-slack: 28.

**Check 3, `check3_breakH2.py`.**
- **Exact (`log3_exact.txt`).** For M ≤ 40 and P inside primes ≤ M, the exact minimum slack over all windows; the formula was validated against true Ω on 57 cases.
  - 35,443 pairs (P, M): 9,787 trivial, 6,837 minimised exactly, 18,819 skipped (modulus > 2·10⁶ or time limit).
  - 2,586,144,493 residue classes scanned; **0 counterexamples**.
  - Smallest slack with positive left side: 2. Smallest ratio right/left: 2.059 (P = {2, 3, 5}, M = 40).
- **Heuristic (`log3_heur.txt`, `log3_heur_gap.txt`).** Coordinate descent on residues, M ≤ 600.
  - 7,527 pairs (P, M), 35,640 descents, **0 counterexamples**.
  - Smallest slack 3; smallest ratio 1.673 (all primes ≤ 47, M = 545).
  - In the gap regime (S₂ < S₀ and Σ 1/p > 1/2; 1,696 instances in the second run): smallest ratio 2.10, smallest slack 3.

**Check 4, `check4_Rprime.py` → `log4_Rprime.txt`.** 25,534 instances (n ≤ 10, max A ≤ 169, x from 0 to 10⁷, Y from 3 to 50). 8,842 had ties in P⁺, 16,926 a prime in T, 7,422 had S = ∅. B_S was a minimum cover (DP), a greedy cover, or a minimum cover padded with multiples of the m_i.
- **Hypothesis p ≥ |B_S| + |T_{≤p}| true:** 64,307 (instance, cover) pairs, 1,157,526 runs with random and adversarial choices. Stuck 0; ∏A ∤ ∏B 0; |B| > |B_S| + 2t 0 (the bound is attained). Exhaustive over all γ sequences on 4,000 pairs (501,512 leaves): never stuck.
- **Hypothesis false:** 4,873 pairs, 87,714 runs, 5,204 stuck. Missed by exactly 1: 1,965 pairs, 75 stuck.

**Check 5, `check5_misc.py` → `log5_misc.txt`.**
- Problem 8 and the Y table of problem 2.
- Y − π(Y − 1) nondecreasing up to 1.2·10⁷.
- Condition (2) and the final bounds of Consequences 1 and 2 on 40,000 random configurations.
- Poisson root 1.146193; π(q − 1) ≤ (q − 1)/2 for odd primes q < 2·10⁶.

## 5. Not checked
- (H_c) for any c, and the claim that c = 97/10 is Lean-checked. Consequence 3 is unconditional only if that holds.
- Step 1 (LP duality, rounding) was checked by hand only; no LP was solved. Check 4 tests p ≥ |B_S| + |T_{≤p}|, not (2) with a real c.
- Part A's explicit corollaries and `bound_table.py`; Lemma M beyond the one fact used in Step 3′.
- Everything cited but not in the file: Chen's paper and repository ("threshold 4", "affine certificate"), Corollary G, Section 7, fact C′.
- (H_2[P]) between the thin and thick cases is neither proved nor refuted. The exact search covers only M ≤ 40 with modulus ≤ 2·10⁶; larger M is heuristic.
- Theorem A exhaustively only for primes ≤ 23 (M ≤ 8000, or L ≤ 60 for large moduli). The first failure of σ ≥ τ was searched only inside primes ≤ 23 and L ≤ 150.

Files in this folder: check1_identities.py, check2_theoremA.py, check3_breakH2.py, check4_Rprime.py, check5_misc.py, log1_identities.txt, log2_A1.txt, log2_A2.txt, log2_B.txt, log2_C.txt, log3_exact.txt, log3_heur.txt, log3_heur_gap.txt, log4_Rprime.txt, log5_misc.txt.
