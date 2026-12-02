*Saved by the coordinating session from the referee's final message, unchanged apart from this note. The referee's own attempt to write this file was refused by the tool harness ("subagents should return findings as text"), so it returned the report as text. Scripts and logs in this folder are the referee's own.*

# Referee report on Theorem S″ (Part C)

**I found no error and no gap in Part C; the only problems are wording-level.**

Independence: I read only `paper_under_review.md`, wrote all code from scratch, and did not open any parent or sibling folder or the author's scripts.

## 0. Summary

Every sentence of Part C was re-derived by hand and every floor, ceiling and count recomputed. A direct exact search over 544,372,139 windows found no counterexample.

* **By hand (complete):** Lemma Sm′ (whole induction), Lemma P, (O1), (O2), Steps 0 to 6, the tail argument of C′ for L ≥ 2⁴⁰, and the proofs of Lemma M, Sm, Sm⁺ in Parts A and B.
* **By computation only:** fact C′ for L ≤ 2⁴⁰ and fact C for L ≤ 2³² (finite checks; my counts equal the author's).
* **By hand and confirmed by computation:** all numerical values in Steps 4 to 6, Lemma P, (O1), (O2), the construction of Lemma Sm′.

## 1. Verdicts

| Item | Verdict |
|---|---|
| Counting fact C′ | correct |
| Lemma Sm′ | correct |
| Lemma P | correct |
| (O1), (O2) | correct |
| Step 0 | correct |
| Step 1 | correct |
| Step 2 | correct with minor repairs (wording, 2.1) |
| Step 3 | correct |
| Step 4 | correct |
| Step 5 | correct with minor repairs (wording, 2.2, 2.3) |
| Step 6 | correct |
| Use of Parts A, B in Part C | correct |

### 1.1 Invocations of earlier results

* **Lemma Sm, Step 2:** X is 11-smooth, W = I, |I| = M ≥ max X. Only k ~ μ(k) is used.
* **Lemma Sm, Step 4 (twice):** Y and Y ∖ Y₁₁ are 11-smooth, W = I. Only k ~ μ(k) and N(Y) ⊆ H ∖ {f₀} are used.
* **Lemma Sm′, Step 5(5b):** X\* is 13-smooth and max X\* ≤ M (p̃δ ≤ 13δ < q\*δ ≤ M). There is no critical c, because 13c ∈ X\* forces c = δ and δ has N ≥ 17 multiples. The extra property (k/P⁺(k)) | μ(k) is used here, with P⁺(p̃δ) = p̃.
* **Lemma Sm′, Step 6:** X is 13-smooth, W = I. Only k ~ μ(k) is used.
* **Others:** Lemma P in Step 2; C′ inside Sm′; (O1), (O2) in Step 5; Lemma M for the final "Hence". Lemma Sm⁺ is not invoked in Part C.

### 1.2 The points I was asked to examine

* **Step 2 (a) to (c):** complete. (c) needs S ≠ ∅, which holds in this branch.
* **Case A versus Case B:** exhaustive, because Step 1 bounds all primes by 23, so "no big prime divides δ" means "δ is 11-smooth".
* **Step 5 sub-cases:** exhaustive.
  * q\* = 17 forces S′ = {17}.
  * q\* = 19 allows S′ = {19} or {17, 19}. For 5 | δ and 3 | δ, |Π′ ∖ T′| ≥ 3 resp. ≥ 2 beats |S′| − 1 ≤ 1 either way. For δ = 2^a, |S′| = 1 dies at once (3 ∉ T′) and |S′| = 2 is the case treated.
  * Whether 13 ∈ S is irrelevant: it only puts 13 into T′.
  * The split by primes of δ is exhaustive by (5a) and δ ≥ 2.
* **Step 6:** r ≤ 5 means δ is not critical, so Sm′ applies directly; r = 13 is Case A. For r = 7 the left side of (†) is ≤ 3 and the right side ≥ m₃(13) = 2; for r = 11 they are ≤ 2 and ≥ m₄(13) = 1.
* **Lemma Sm′, transfer of (H_i):** correct for (X₁/p, W/p) and (X₂, W).
  * ℓ is well defined: c divides an element of X, so i ≤ ℓ ≤ 5.
  * ℓ is equal in both instances: for c′ = 1 because P⁺(p) = p_{i+1}; for c′ ≥ 2 because P⁺(pc′) = P⁺(c′).
  * The case c = 1 at level i ≥ 3 arises only right after a division by p_{i+1} (13 is prime, so it never passes through X₂). That is why "ℓ = i" is the right convention.
  * The case |W| = 13 is correct, and the strong induction is legitimate.
  * (H₀) ⇔ (†) is right: for ℓ ≤ 2 the inequality is automatic with 6 ≤ 13, 5 ≤ 6, 4 ≤ 4.
* **Step 5(5b):** X\* satisfies the hypotheses. The swap is valid because proxy hosts lie in L ⊆ H and every element of L is adjacent to every qδ.
* **Step 4:** the Claim is correct. "Any 10 consecutive integers contain one coprime to 210" is true (longest run without one is 9). The count 3 + 3 + 7 = 13 is right.
* **Step 6 reduction to {121u, 128u, 143u}:** correct and sharp; the closure of size 3 occurs (for example M = 143, δ = 11).

## 2. Problems found (all severity: wording)

**2.1 Step 2, existence of δ.** *"Otherwise let δ be that unique integer."* Lemma P gives only "at most one".
Repair: "Otherwise some k ∈ X has a big prime factor p, and by Step 1 𝒜(k/p) ⊆ H has at least p ≥ 13 elements. So such an integer exists; it is unique, and we call it δ. In particular S ≠ ∅."

**2.2 Step 5(5a), a prime silently assumed different from q\*.** *"… and such an element lies in L iff p | t."* This needs p ≠ q\*. It holds because δ is 11-smooth and q\* ≥ 17.
Repair: add "(p ≤ 11 < q\*)". The same applies, trivially, to "in L iff 7 | t" and "iff 11 | t" in Step 6.

**2.3 Step 5, q\* defined twice.** *"let q\* = max S′"*, after Step 2 set q\* = max S.
Repair: "then q\* = max S = max S′".

**2.4 Lemma Sm′, X₃ step, chain not closed.** *"|X| ≤ s_i(|W|) ≤ m_i(|W|) by C′."*
Repair: "|X| ≤ s_i(max X) ≤ s_i(|W|) ≤ m_i(|W|) ≤ #{b ∈ W : gcd(b, Q_i) = 1}".

**2.5 Lemma Sm′, definition of ℓ.** *"define ℓ = i if c = 1, and otherwise by p_{ℓ+1} = P⁺(c)"*. It is not said why ℓ exists.
Repair: add "(c divides an element of X, so its prime factors lie in R_i and i ≤ ℓ ≤ 5)".

**2.6 Fact C′, description of the computation.** *"116,856 smooth values at level 0"*. Only level 0 is quoted, and it is the trivial level.
Repair: quote all levels: 116,856 / 14,132 / 2,244 / 421 / 74 / 10.

**2.7 Theorem, first paragraph.** *"Only h ≤ 23 and |X| ≥ h + 1 are used."* Also used: X ⊆ {2..M} and |I| = M.
Repair: state what is proved: "for every window of length M and every X ⊆ {2..M}, |N(X)| ≤ 23 implies |X| ≤ |N(X)|".

**2.8 Notation clashes.**
* g: g(A, x), g(n), g(N) in Lemma P, exponent in D·r^g.
* n: |A| and ⌊pq\*/p̃⌋ in (5c).
* r: big prime in Case A, P⁺(c) in Sm′ and Step 6, r_p in Lemma M.
* L: 𝒜(δ) and the length variable in C′.
* S, S′ (sets of primes), S_i, S_i′ (statements), S₅, S₇ (sets of window elements).

Repair: rename.

**2.9 Step 4, ε = 10.** *"Lemma Sm applied to Y ∖ Y₁₁ gives |Y| − 1 ≤ h − 1."* This presupposes |Y₁₁| = 1.
Repair: "gives |Y ∖ Y₁₁| ≤ h − 1; if Y₁₁ = ∅ this contradicts |Y| ≥ h".

## 3. Computations

Python 3.14, at most 8 processes, no run over 9 minutes.

### 3.1 `c1_counting.py` (`log_c1.txt`): facts C and C′

* R_i-smooth L in [2, 2⁴⁰], six primes: 116,856 / 14,132 / 2,244 / 421 / 74 / 10 values at levels 0 to 5.
* The only failures are (i, L, s, m) = (3, 13, 3, 2), (4, 13, 2, 1), (5, 13, 1, 0). At L = 14 the inequality holds again (3 ≤ 3, 2 ≤ 2, 1 ≤ 1).
* Independently of the reduction to smooth L: every L ≤ 20,000 at every level fails only at L = 13, levels 3, 4, 5.
* m_ℓ(13) = 13, 6, 4, 2, 1, 0.
* Fact C (five primes, ≤ 2³²): 17,194 / 2,182 / 350 / 63 / 9 values, no failure.
* Tail constants: 41⁶ = 4,750,104,241 < 2⁴⁰/5; (42/41)⁶ ≈ 1.156; threshold 61,600; for C, 33⁵ < 2³²/5 and threshold 1,680.

### 3.2 `c3_small.py` (`log_c3.txt`): Lemma P, (O1), (O2), e-values

* Lemma P: all d < d′ ≤ 60, M from 12d′+1 to 24d−1, all x mod lcm(d, d′). That is 870 pairs and 267,876,522 cases with both progressions ≥ 13. The minimum union is 25, so the lemma has slack 1 in this range.
* (O1) minimum 7; (O2) minimum 5.
* All n and e(p, p̃) of Step 5 and all floors of Step 6 match the text.

### 3.3 `c2_sm.py` (`log_c2_A/B/C.txt`): Lemma Sm′, Sm, Sm⁺

The proof's construction is implemented literally. Every output is verified exactly: injective, in W, k ~ μ(k), (k/P⁺(k)) | μ(k). Strict mode also asserts the transfer of (H_i) to both sub-instances, the window sizes, and (H₀) ⇔ (†). A separate exact maximum matching tests the statement independently of the method.

* **Suite A** (maximal (†)-admissible subsets of all 13-smooth numbers ≤ |W|): 514,912 windows, 532,410 sets, all constructed and verified. Coverage:
  * every |W| ≤ 120 with x < 2,400;
  * full (|W|, offset, J mod Q) coverage for c ∈ {7, 11, 14, 21, 22, 28, 35, 42, 49, 56};
  * random engineered windows for critical c ≤ 400.
* **Suite C** (every critical c ≤ 99, 28 values; every (|W|, offset) with exactly 13 multiples; J in each minimal block; two lifts): 154,100 windows, 296,352 maximal sets, all constructed and verified.
* **Suite B** (random subsets, |W| = max X + 0..30; 42,516 instances of the |W| = 13 ∋ 13 case): 282,974 instances. In the 259,123 where (†) holds the construction succeeded with all strict assertions. Lemma Sm⁺ on the 11-smooth part never failed in 282,953 runs.
* **When (†) fails** (189,213 instances across the suites) the proof's construction fails every time, as expected, but an injection with (k/P⁺(k)) | μ(k) exists in every case. In my samples (†) is needed by the method, not by the statement.

### 3.4 `c4_claims.py`, `c4b_claims.py` (`log_c4.txt`, `log_c4b.txt`): claims that use only h ≤ 23

* **Step 3:** 1,237,213 (window, δ) cases, no failure; |X| = N − 1 is attained.
* **Step 4, pairs {k₀, y} with |N| ≤ 23:** 159,513 pairs. All facet claims hold. None was adjacent to an f₀, so the Claim was tested only vacuously in this form.
* **Step 4, relaxed form** (H = L ∪ N(y), which is all the Claim's proof uses): 666,888 pairs, 1,269 adjacent to an f₀ (type δ = 104, y = 1331). In all of them 11 | y, ε = 10, N = 13 and N(y) ∖ L ⊆ 𝒜(y/11). In all of them N(k₀) ⊄ H.
* **Step 4, ε = 10 count:** 14,590 configurations; at most 7 eleven-smooth y (the bound is 13).
* **Step 5:** 1,541,879 windows; (5a) checked 426,179 times and (5c) 722,088 times, no failure. Minimum neighbourhood sizes found (the proof needs ≥ 24):

| Case | Set | Minimum found |
|---|---|---|
| q\* = 17, δ = 2^a | {17δ, 3δ, 5δ} | **24** |
| q\* = 17, 3 ∣ δ | {17δ, 5δ, 7δ} | 27 |
| q\* = 17, 5 ∣ δ | {17δ, 7δ} | 29 |
| q\* = 17, 7 ∣ δ | {17δ, 11δ} | 30 |
| q\* = 19, δ = 2^a | {19δ, 5δ, 7δ} | **24** |
| q\* = 19, δ = 2^a | {19δ, 3δ} | 25 |
| q\* = 19, 3 ∣ δ | {19δ, 5δ} / {19δ, 7δ} | 27 / 25 |
| q\* = 19, 5 ∣ δ | {19δ, 7δ} / {19δ, 11δ} / {19δ, 13δ} | 32 / 28 / 27 |

* **Step 6, reduced exhaustive** (full period):
  * all 4,004 windows of length 91..98 with exactly 13 multiples of 7: min |𝒜(7) ∪ 𝒜(11) ∪ 𝒜(13)| = **24**;
  * all 858 windows of length 143..154 with exactly 13 multiples of 11: min |𝒜(11) ∪ 𝒜(13)| = **23**.
* **Step 6, unreduced:**
  * r = 7: 1,891,094 windows, always ≥ 24.
  * r = 11: 1,894,902 windows, always ≥ 23. In the 151,962 windows with exactly 23, every k with N(k) ⊆ H lies in {121u, 128u, 143u}.
  * A separate definition-level check (no engine) on 901 windows gave the same closures.

### 3.5 `engine.py`, `c5_search.py`, `c8_positive_control.py`: direct counterexample search

Strong form tested (equivalent to the theorem): no window and no X ⊆ {2..M} with |N(X)| ≤ 23 and |X| > |N(X)|. Each window is decided exactly: maximum matching on K = {k : |N(k)| ≤ 23}, and if K is unsaturated, an exact search for a violator with |N(X)| ≤ 23.

Engine checks:
* neighbourhoods agree with the gcd definition on 300 random windows;
* agreement with brute force over all subsets for all 282 windows with M ≤ 13;
* 60,000 random bipartite graphs against brute force (33,487 containing a small violator), no mismatch.

| Run | Windows | Violators |
|---|---|---|
| Exhaustive, 2 ≤ M ≤ 33, all x mod lcm(1..⌊M/2⌋) | 3,727,362 | 0 |
| Exhaustive, 34 ≤ M ≤ 37 | 49,008,960 | 0 |
| Exhaustive, M = 38 (period 232,792,560) | 232,792,560 | 0 |
| Exhaustive, M = 39 (period 232,792,560) | 232,792,560 | 0 |
| Windows containing a number divisible by every modulus, all positions, 2 ≤ M ≤ 901 | 406,350 | 0 |
| x = 0..39, 2 ≤ M ≤ 1501 | 60,000 | 0 |
| Random and engineered, run 1 | 5,945,610 | 0 |
| Random and engineered, run 2 | 19,638,737 | 0 |
| **Total** | **544,372,139** | **0** |

Engineered families (exactly N multiples of δ, all offsets, cofactor block J random up to 10¹² or in the stated class with random lift), runs 1 + 2:

| Family | Parameters | Windows |
|---|---|---|
| (i) Step 6, r = 7 | δ = 7u′ ≤ 210, N = 13, J ≡ 24..36 mod 30 | 305,662 |
| (ii) Step 6, r = 11 | δ = 11u ≤ 176, N = 13, J ≡ 114..126 or 84..96 mod 210 | 362,089 |
| (iii) Step 4 | δ = 13D ≤ 156 and 169, 338, N = 13 | 281,123 |
| (iii) Step 4 | the same plus 17D, 19D (D ≤ 8), N = 13..22 | 182,473 |
| (iv) Step 5 | δ 11-smooth ≤ 96, N = 17..22 | 442,839 |
| (iv) Step 5 | δ ∈ {2^a, 3·2^a, 9·2^a, 27, 54}, N = 17..22 | 855,223 |
| (v) | δ 11-smooth ≤ 150, N = 13..16 | 376,958 |
| Uniform random | 24 ≤ M ≤ 1500 | 1,301,061 |
| Around T·u/v | T = lcm(1..M), v ≤ 26 | 8,342,081 |
| Common multiple of 2 to 6 random moduli in (M/24, M/2] | | 13,134,838 |

In every window of every run K was saturated: the whole set of elements with at most 23 neighbours could always be matched.

### 3.6 Side checks: `c6_lemmaM.py`, `c7_fullhall.py`, `c9_slack.py`

* **Lemma M:** 161,565 random (A, x) with |A| ≤ 24. A saturating matching was always found; B built as in the proof has ∏A | ∏B and |B| ≤ 2|A| (ratio 2 attained).
* **Full Hall condition** (not needed): the full set {2..M} is matchable in all 844,482 windows with M ≤ 27 (exhaustive) and in 80,295 random or aligned windows with M ≤ 600.
* **Raised bound:** no violator with the bound 23 raised to 30 (235,191 windows) or 40 (210,626 windows).
* **Slack:** in 21,611 windows the maximum of |X| − |N(X)| over connected closed X with |N(X)| ≤ 23 was always ≤ −1.

### 3.7 Surprises

1. Several counts in the proof have zero slack and are right: Step 3 (N − 1 attained), Step 5 for δ = 2^a (24 attained for both q\*), Step 6 (24; and 23 with closure {121u, 128u, 143u}), C′ around L = 13. An off-by-one there would have shown.
2. (†) never mattered for the conclusion of Lemma Sm′ in 189,213 failing instances. If Sm′ holds unconditionally, Step 6 is unnecessary. This is not proved.
3. The sub-case "ε = 10, Y₁₁ ≠ ∅" of Step 4 never occurred together with N(k₀) ⊆ H. The proof's counting argument does not need this and is correct as written.
4. Lemma P is not sharp in the tested range (minimum 25).
5. No Hall violator of any size appeared anywhere, including for the full set {2..M}.

## 4. Not checked or not finished

* The theorem is verified exhaustively only for M ≤ 39. Beyond that the search is a sample, not a proof.
* C and C′ beyond 2³² resp. 2⁴⁰ rest on the hand-checked tail argument only.
* Engineered families cover all offsets and the stated residue classes of J, but other moduli only through random lifts.
* I did not see `smooth_lemma.py`, `ext23_checks.py` or "Section 7.3". I can only say my own computations give the same numbers.
* Lemma M, Sm, Sm⁺ were re-derived by hand and sample-tested, but were not the primary object.
* The observations in 3.7 (items 2, 3, 5) are empirical.
* No proof-assistant verification.

## Files

All in this folder:

* Scripts: `engine.py`, `c1_counting.py`, `c2_sm.py`, `c3_small.py`, `c4_claims.py`, `c4b_claims.py`, `c5_search.py`, `c6_lemmaM.py`, `c7_fullhall.py`, `c8_positive_control.py`, `c9_slack.py`
* Logs: `log_c1.txt`, `log_c2_A.txt`, `log_c2_B.txt`, `log_c2_C.txt`, `log_c3.txt`, `log_c4.txt`, `log_c4b.txt`, `log_c5_exh_2_33.txt`, `log_c5_exh_34_37.txt`, `log_c5_exh_38_part0.txt` to `part2`, `log_c5_exh_39_part0.txt` to `part2`, `log_c5_struct.txt`, `log_c5_rand1.txt`, `log_c5_rand2.txt`, `log_c6.txt`, `log_c7.txt`, `log_c8.txt`, `log_c9.txt`

One caveat on `log_c5_struct.txt`: its "near0" line counts 118,500 windows because each window with x = 1..39 is generated twice; the distinct count is 60,000, as in the table.
