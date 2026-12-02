*Saved by the coordinating session on 12 November 2026 from the text the referee agent returned, because the tool did not let the agent write this file. The scripts and logs in this folder are the referee's own. The coordinating session checked that the files named below exist, re-read the main log lines (0 failures each), confirmed that Lemma 9.8 is at line 694 of the note in Section 9.6, and confirmed that none of the referee's Python processes is still running.*

# Referee report 16: Lemma H and Proposition T

**Scope.** I refereed Sections 1 (Lemma H) and 2 (Proposition T) of `referee16/paper_under_review.md`, the draft of 11 November 2026. I also compared each citation [C1] to [C5] in its Section 0 with `erdos708_note.md`: Section 3, Sections 9.6 and 9.7, and Section 9.9 (Steps 1 and 2 of the proof of Theorem G).

**Independence.** I am an AI referee, not a human. I read nothing else in the project: not `HANDOFF.md`, and not the `referee*`, `four/` or `lpscan/` folders. The only code I ran is my own, in `referee16/`.

## 1. Verdicts

| Item | Verdict |
|---|---|
| **Lemma H** | **Correct as written.** Every step checks by hand. The wording points in Section 5 would make it easier to follow; none is needed for correctness. |
| **Proposition T** | **Correct as written.** Every step checks by hand. One wording point should be fixed: the last sentence of the statement should say "at most three prime factors *counted with multiplicity* (Ω(a) ≤ 3)". Read with ω (distinct primes) it is a different claim, and the proof does not cover it. |
| [C1] | Matches the note: Theorem R and its proof in Section 3, with c = 2. |
| [C2] | Matches the note: Section 9.9, Steps 1 and 2 of the proof of Theorem G. These two steps are identities that hold without Statement (M). The text could say so, because Theorem G itself is conditional on (M). |
| [C3] | Matches the note. It is Lemma 9.8 combined with Theorem D and E₁ ≤ \|Q\|. That is exactly the "In words" sentence after Theorem D and the displayed inequality in the proof of Theorem D. One slip of location: Lemma 9.8 is in **Section 9.6** of the note (line 694), not 9.7. |
| [C4] | Matches Lemma 9.12 exactly. The two arguments of the min are written in the other order, which does not matter. |
| [C5] | Matches the proof of Lemma 9.13 exactly: the definition of V(D), the bound \|V(D)\| ≥ m_D, the injectivity of (D, i) ↦ ∏D·v_i, and values ≤ ℓ. |

- **No counterexample was found.** Every computation in Section 6 passed with 0 failures.
- **Proposition T has a great deal of room** in every case I found. The largest ratio of left side to right side was 1/3.
- **Lemma H also has room overall:** at most about 20% of its allowance was used. But its Step 2 bound is often attained exactly in a single window, and so is its per-prime Step 3 bound.

## 2. The citations, checked against the note

### [C1]

**What Theorem R assumes (note, line 20):** c ≥ 2 real, (H_c), n ≥ 1, and an integer Y ≥ 3 with Y − π(Y − 1) ≥ cn.

**How the proof is set up (lines 38 to 75).** It fixes A and x. It defines T = {a : P⁺(a) ≥ Y} and S = A ∖ T, which is the paper's S = {a ∈ A : P⁺(a) < Y}.

**Where the hinge inequality enters.** (H_c) is used only in the step "Value" (line 52), with m = M and the weight w_z.
- Here z is the optimal dual vector. It is supported on 𝒫, the set of primes dividing ∏S, and satisfies 0 ≤ z_p ≤ 1 (line 50).
- The chain is Σ_S w_z(a) ≤ cs + Σ_{k≤M}(w_z(k) − c)⁺ ≤ cs + Σ_I (w_z(b) − 1)⁺.
- What this delivers is τ* ≤ cs. Since τ* = Σ_S w_z − Σ_I (w_z − 1)⁺, that is exactly the [C1] form Σ_S w(a) ≤ 2|S| + Σ_I (w(b) − 1)⁺, with c = 2, for that one weight.

**The duality formula, re-derived by hand.**
- The dual of: minimise Σ y_b subject to Σ_b v_p(b) y_b ≥ R_p and 0 ≤ y ≤ 1,
- is: maximise Σ_p R_p z_p − Σ_b u_b subject to u_b ≥ w_z(b) − 1 and u, z ≥ 0,
- and Σ_p R_p z_p = Σ_S w_z(a).

I did not re-derive the rest of the LP argument, which was to be taken as given.

**The rest of the proof uses no hinge inequality.**
- The rounding, Step 2 (which uses c ≥ 2 and Y − π(Y − 1) ≥ cn) and Step 3 use none.
- The case S = ∅ uses none at all.
- With c = 2 they give |B| < 2s + π(Y − 1) + 2t = 2n + π(Y − 1). When S = ∅ they give |B| ≤ 2n < 2n + π(Y − 1).

So [C1] is accurate, for each (A, x), with the same hypotheses.

### [C2]

The note's Section 9.9 (lines 962 to 972) sets up:
- z_q ∈ [0, 1] for every prime q, and w = Σ z_q v_q counted with multiplicity;
- ℓ(s, z) = (s + z − 1)⁺ − (s − 1)⁺, with 0 ≤ ℓ ≤ z and ℓ non-decreasing in s.

Step 1 proves (w(n) − 1)⁺ = Σ_i ℓ(σ_{i−1}, z_{r_i}), where σ_{i−1} = w_{<p}(n) + (j − 1) z_p for the j-th copy of p. Step 2 sums this over a finite set X of positive integers, using X/p^j = {n/p^j : p^j | n} and w_{<p}(n/p^j) = w_{<p}(n).

All of this is word for word what [C2] says, with the same definitions of w_{<p}, X/p^j and ℓ. Steps 1 and 2 do not use (M); only Step 3 does.

Edge cases:
- n = 1 gives an empty sum, and (w(1) − 1)⁺ = 0.
- For p = 2, w_{<2} = 0.
- Primes p > max X contribute nothing.

### [C3]

**What the note proves.**
- Lemma 9.8 (Section 9.6, line 694): for J a set of L ≥ 1 consecutive positive integers and Q a finite set of primes, Z(J; Q) = z₀(L; Q) − z₂(L; Q) − E₁(J; Q) + Δ(J; Q), with 0 ≤ E₁ ≤ |Q|.
- Theorem D (line 781): for every finite P, every M ≥ 1 and every window of M consecutive positive integers, Δ ≥ z₂(M; P) − Λ(M; P).
- Together: Z(K; Q) ≥ z₀(ℓ; Q) − |Q| − Λ(ℓ; Q) for every ℓ ≥ 1 and every K of ℓ consecutive positive integers. This is the "In words" sentence (line 797) and the display in the proof of Theorem D (line 791).

**The definitions agree with the paper's.**
- z₀ counts the u with 1 ≤ u ≤ ℓ that no prime of Q divides, so z₀(0; Q) = 0.
- Z(K; Q) counts the elements of K that no prime of Q divides.
- Λ is the recursion at line 777, and Λ ≥ 0 is stated at line 779.

**Edge cases.**
- Q = ∅ is fine: then Λ = 0 and Z = ℓ = z₀.
- ℓ = 0 is excluded from [C3] and handled separately in Lemma H, Step 2.

### [C4]

Lemma 9.12 (line 799) is about sets D ⊆ P with |D| even, |D| ≥ 2 and ∏D ≤ M. It defines:
- r_D = min D and L_D = ⌊M/∏D⌋;
- m_D = min(n_{r_D}, z₀(L_D; P_{<r_D})), where n_{r_D} = |P_{<r_D}|;
- U(M; P) = Σ m_D,

and proves Λ(M; P) ≤ U(M; P). With (M, P) = (ℓ, Q) this is [C4] exactly. Each D is a set, so its primes are distinct.

### [C5]

The proof of Lemma 9.13 (lines 811 to 819) uses V(D) = {1 ≤ u ≤ L_D : every prime factor of u is below r_D, and at most one prime of P divides u}. It proves:
- |V(D)| ≥ m_D, in both cases L_D < r_D and L_D ≥ r_D;
- (D, i) ↦ ∏D·v_i, for 1 ≤ i ≤ m_D, is injective, with values ≤ M.

I re-checked the injectivity argument. The |D| largest prime factors of k, counted with multiplicity, are the elements of D. If |D′| > |D|, then |D′| ≥ |D| + 2 because both are even, and that puts two primes of P into v, which is excluded. [C5] states exactly this, with (M, P) = (ℓ, Q).

## 3. Lemma H, step by step

**Statement.** p is prime, H is a set of primes below p (finite, possibly empty), L ≥ 1, and J is a set of L consecutive positive integers. If H = ∅, both sides are 0; in particular this covers p = 2.

### Step 1

- **Window side.** Send each H-divisible c ∈ J to (a, c/a), where a is the least prime of H dividing c. Then c/a ∈ J/a, and no prime of Q_a = H_{<a} divides c/a: such a prime is ≠ a and would divide c. Conversely, if j ∈ J/a has no prime factor in Q_a, then c = aj ∈ J and a is the least H-prime of c. So the count is Σ_a Z(J/a; Q_a).
- **Initial-segment side.** The same argument on {1, …, L}, where {1, …, L}/a = {1, …, ℓ_a}, gives Σ_a z₀(ℓ_a; Q_a).

Correct, including ℓ_a = 0.

### Step 2

J/a is a set of consecutive positive integers with at least ℓ_a elements (Section 0).
- For ℓ_a ≥ 1, take K ⊆ J/a of exactly ℓ_a consecutive elements. [C3] applies with ℓ = ℓ_a ≥ 1, so Z(J/a; Q_a) ≥ Z(K; Q_a) ≥ z₀ − n_a − Λ.
- Together with Z ≥ 0 this gives Z ≥ max(0, z₀ − n_a − Λ) = z₀ − min(z₀, n_a + Λ) = z₀ − m_a.
- For ℓ_a = 0, z₀ = 0 = m_a.

Correct.

### Step 3

**The min inequality.** For γ ≥ 0, min(α, β + γ) ≤ min(α, β) + γ: if α ≤ β the left side is ≤ α, and otherwise it is ≤ β + γ. It is applied with α = z₀(ℓ; Q), β = n_a and γ = Λ(ℓ; Q) ≥ 0. Then [C4] (Λ ≤ U) gives m_a ≤ min(z₀, n_a) + U(ℓ; Q). This is the right γ. The text does not name it, but nothing else fits.

**(i) Size of V_a.**
- Case ℓ < a: every v ≤ ℓ has all its prime factors ≤ ℓ < a. A prime of H dividing such a v lies in H_{<a} = Q. So a v ≤ ℓ with no prime factor in Q has no prime factor in H, and lies in V_a. Hence |V_a| ≥ z₀(ℓ; Q).
- Case ℓ ≥ a: the number 1 and the n_a primes of Q (each < a ≤ ℓ) all lie in V_a, so |V_a| ≥ n_a + 1.
- In both cases |V_a| ≥ min(z₀, n_a). Correct.

**(ii) The sets D.** The D and the v_i are those of [C4] and [C5] for (ℓ, Q) = (ℓ_a, Q_a). By [C5], ∏D·v_i ≤ ℓ and the map (D, i) ↦ ∏D·v_i is injective.

**Where the numbers land.** Every number built is ≤ a·ℓ_a ≤ L. Every prime factor of k/a is < a:
- for kind (i), because v ∈ V_a;
- for kind (ii), because D ⊆ Q and the prime factors of v_i are < min D < a.

So P⁺(k) = a and v_a(k) = 1, and the map lands in {k ≤ L : P⁺(k) = a}. Correct.

**Disjointness and distinctness.**
- For kind (i), at most one prime of H divides k/a = v. For kind (ii), the |D| ≥ 2 primes of D ⊆ Q ⊆ H divide k/a. So no number is of both kinds.
- Within kind (i), distinct v give distinct a·v. Within kind (ii), [C5] gives distinctness.
- Numbers built for different a have different P⁺.

So min(z₀, n_a) + U(ℓ_a; Q_a) ≤ #{k ≤ L : P⁺(k) = a}. Summing over a gives the claim; the a with ℓ_a = 0 have m_a = 0. Correct.

**A remark on the per-prime bound.** It really is prime by prime: no number is moved from one a to another. The note's Lemma 9.13, by contrast, has to move numbers between different q. The difference is that here the numbers are counted by their largest prime, and all of U(ℓ_a; Q_a) is placed above a. I verified the bound prime by prime (Section 6). It is often attained with equality, for example at H = {2, 3}, L = 3, a = 3.

### Step 4

By Steps 1 to 3, LHS = Σ_a Z(J/a; Q_a) ≥ Σ_a z₀ − Σ_a m_a ≥ #{u ≤ L : H-div} − #{k ≤ L : P⁺(k) ∈ H}.

Every k with P⁺(k) ∈ H is H-divisible and has P⁺(k) < p. So {k : P⁺(k) ∈ H} ⊆ {u ≤ L : H-div, P⁺(u) < p}. Subtracting the smaller set leaves at least #{u ≤ L : H-div} − #{u ≤ L : H-div, P⁺(u) < p} = #{u ≤ L : H-div, P⁺(u) ≥ p}. The direction of the inequality is right.

**Conclusion: given [C3], [C4] and [C5], the text as written proves Lemma H.**

## 4. Proposition T, step by step

### The reduction to (∗)

w(a) ≤ 2 + (w(a) − 2)⁺. Summed over S, this shows that (∗) for the weight of [C1] implies the [C1] inequality. So proving (∗) for every weight is more than enough.

### The identity [C2]

Apply [C2] with X = I, which is a finite set of positive integers because x ≥ 0. It writes RHS = Σ_{(p,j)} T(p, j), where T(p, j) = Σ_{c ∈ I/p^j} ℓ(w_{<p}(c) + (j − 1) z_p, z_p) ≥ 0.

Each pair (p, j) is a separate term, so nothing is counted twice. The identity is a sum over pairs (n, i), regrouped by (p, j), and each (n, i) belongs to exactly one (p, j). I checked this term by term with exact arithmetic.

### The elements of S

Every a ∈ S has a ≥ 2 and Ω(a) ∈ {1, 2, 3}.
- If Ω(a) ≤ 2, then w(a) ≤ 2.
- If a = r₁r₂r₃ with r₁ ≤ r₂ ≤ r₃, then (z₁ + z₂ + z₃ − 2)⁺ ≤ (z₁ + z₂ − 1)⁺ because z₃ ≤ 1, and (z₁ + z₂ − 1)⁺ = ℓ(z₁, z₂) because (z₁ − 1)⁺ = 0.

Correct, with equality when z₃ = 1.

### Case A: r₁ = r₂ = p

- u = r₃ = a/p² ≤ ⌊M/p²⌋, and a ↦ u is injective, so there are at most ⌊M/p²⌋ such a.
- Every c ∈ I/p² has ℓ(w_{<p}(c) + z_p, z_p) ≥ ℓ(z_p, z_p), because ℓ is monotone and w_{<p} ≥ 0.
- |I/p²| ≥ ⌊M/p²⌋.
- So T(p, 2) ≥ ⌊M/p²⌋·ℓ(z_p, z_p) ≥ the sum of the Case A terms for p.

This also covers r₁ = r₂ = r₃ = p (then u = p and p³ ≤ M) and p = 2. Correct.

### Case B: r₁ < r₂ = p, so p ≥ 3

**The sources.** u = r₁r₃ ≤ ⌊M/p⌋ = L.
- This covers r₂ = r₃ too: then u = r₁p and r₃ = p ≥ p.
- a ↦ u is injective.
- w_{<p}(u) = z_{r₁}, because r₁ is the only prime factor of u below p and it occurs once.

**ℓ as a measure.** For s ≥ 0 and 0 ≤ z ≤ 1, ℓ(s, z) is the length of [1 − z, 1) ∩ (−∞, s). If s ≤ 1, both sides are (s + z − 1)⁺; if s > 1, both are z.

**Applying Lemma H at one level θ.** Take θ ∈ [1 − z_p, 1) ⊆ [0, 1) and H_θ = {r < p : z_r > θ}.
- H_θ is a set of primes below p. Lemma H's hypotheses concern p, H, L and J, not the sources, and here they all hold. So Lemma H applies to (p, H_θ, L, J).
- A source counted at θ has r₁ ∈ H_θ, r₁ | u, and a prime factor r₃ ≥ p. So the counted sources are distinct elements of the right-hand set in Lemma H.
- An H_θ-divisible c has w_{<p}(c) ≥ z_r > θ, since all z ≥ 0.

**Integrating over θ.** Integrating the counting inequality over θ ∈ [1 − z_p, 1) gives Σ_{c∈J} ℓ(w_{<p}(c), z_p) ≥ Σ_u ℓ(z_{r₁}, z_p). Since J ⊆ I/p and ℓ ≥ 0, this gives T(p, 1) ≥ the sum of the Case B terms for p. Correct.

**Degenerate cases.** If L = 0 there are no sources. If z_p = 0, both sides are 0.

### Assembly

Each element with Ω = 3 has a single p = r₂ and falls in a single case. Case A uses only T(p, 2) and Case B uses only T(p, 1). So Σ_S (w − 2)⁺ ≤ Σ_p [T(p, 1) + T(p, 2)] ≤ RHS. Correct.

### Asymptotics

- **The least Y exists.** Y − π(Y − 1) never decreases: each step adds 1 − [Y is prime] ≥ 0. It is also unbounded, so a least admissible Y ≥ 3 exists.
- **Its size.** For this Y, Y ≤ 2n + π(Y) + 1 = 2n + O(n/log n). Hence π(Y − 1) = O(n/log n).
- **The "in particular".** If every element of A has Ω ≤ 3, the hypothesis holds for every Y.

Correct.

**Conclusion: given [C1], [C2] and Lemma H, the text as written proves Proposition T.**

## 5. Wording points (none affects correctness)

1. **Statement of Proposition T, last sentence.** "integers ≥ 2 all of which have at most three prime factors" should read "at most three prime factors counted with multiplicity (Ω ≤ 3)". Section 0 defines Ω with multiplicity, but this sentence does not use the symbol. Under the reading ω ≤ 3 the claim is not covered: 2⁵·3 has ω = 2 but Ω = 6.
2. **[C3].** Lemma 9.8 is in Section 9.6 of the note, not 9.7.
3. **[C2].** Add that Steps 1 and 2 of the proof of Theorem G are identities that do not use (M). Theorem G itself is conditional on (M).
4. **Lemma H, Step 3, first sentence.** Say which γ is used, namely γ = Λ(ℓ; Q), which is ≥ 0 by Section 9.7 of the note, before invoking [C4].
5. **Lemma H, Step 3, last paragraph.** "k/a determines the rest" is vague. Better: "for fixed a, k ↦ k/a is injective; a = P⁺(k) is determined by k; and the two kinds are told apart by the number of primes of H dividing k/a."
6. **Section 0.** "K/d consists of at least ⌊L/d⌋ consecutive positive integers" would be clearer as "K/d is a set of consecutive positive integers with at least ⌊L/d⌋ elements". Either reading suffices, because both proofs only use a subset of exactly ⌊L/d⌋ of them.
7. **Proposition T, Case B.**
   - Fix J before θ. J does not depend on θ, but the text introduces it after "Fix θ".
   - The integrated inequality is first obtained over J. The passage to all of I/p uses J ⊆ I/p and ℓ ≥ 0, which the text leaves unstated.
   - "u counts at θ" should be defined as "z_{r₁} > θ"; the parenthesis almost does this.
8. **Lemma H, Step 3 (ii).** Say explicitly that V(D), L_D and m_D are taken for the pair (ℓ_a, Q_a), so that "at most one prime of Q divides u" refers to Q = Q_a. The text's "for the pair (ℓ, Q)" says this, but only in passing.

## 6. Computations

All scripts and logs are in `referee16/`. I used Python 3.14.7 and NumPy 2.5.4. Each run took at most 10 minutes; I did not measure memory, but the largest arrays were a few hundred MB. Every script works from the definitions in the paper and imports nothing from elsewhere in the project. "Failures" means violations of the claimed inequality or identity.

### Checks that the test code works (including negative controls)

- **`selftest_lemmaH.py` → `selftest_lemmaH.log`.**
  - Compares the vectorised window minimum with plain loops, for 11 sets H, all L ≤ 3∏H, and every x mod ∏H: 0 mismatches.
  - Negative control: dropping the condition "P⁺(u) ≥ p" from Lemma H gives **618 failures**, as it should. So the test does detect violations.
- **`negctrl_C3.py` → `negctrl_C3.log`.** [C3] for 6 sets Q at every window.
  - With the true bound: 0 failures.
  - Without the Λ term: 36 failures. With |Q| − 1 in place of |Q|: 1 failure.
  - So my implementation of Λ matters to the result.
- **`selftest_propT.py` → `selftest_propT.log`.** 300 random triples (z, M, x), with z in multiples of 1/12, M ≤ 400 and x < 2·10⁴, using **exact rational arithmetic** and plain loops.
  - Checked: [C2] term by term for every (p, j); the Case A and Case B source sums; (∗); and agreement with the vectorised code.
  - Result: 0 mismatches and 0 failures.
- **`misc_checks.py` → `misc_checks.log`.** Five small checks, all with 0 failures:
  - ℓ equals the θ-measure, 0 ≤ ℓ ≤ z, and ℓ is monotone (101,281 cases, exact on a grid);
  - K/d is consecutive with at least ⌊L/d⌋ elements (20,000 random cases);
  - min(α, β + γ) ≤ min(α, β) + γ (10⁵ cases);
  - (w − 2)⁺ ≤ ℓ(z₁, z₂), with equality when z₃ = 1 (2,197 exact cases);
  - the θ-integral of the counts equals Σℓ (2,000 Riemann-sum checks).

### Lemma H

**`lemmaH_exhaustive.py 20000` → `lemmaH_exhaustive_p20000.log`, and the rerun `lemmaH_exhaustive_p20000b.log` with an extra tightness measure.** (The logs `lemmaH_exhaustive_p3000.log`, `_p6000.log` and `_test.log` are smaller trial runs.)
- **Range.** All **952** nonempty sets H ⊆ {primes < 50} with ∏H ≤ 20,000.
  - Every L from 1 to ∏H − 1, and every L ≤ 3∏H when ∏H ≤ 400.
  - Every x mod ∏H. Since the left side is periodic in x with period ∏H, this covers every window.
- **Which p.** Tested at p = the next prime after max H. That is the strongest case, because the right side decreases as p grows. For ∏H ≤ 2000, also tested at every prime p < 60 above max H.
- **Result: 7.02·10¹⁰ triples (H, L, x), 0 failures.**
- **Why L < ∏H suffices.** Write P = ∏H and deficit(L) = #{u ≤ L : H-div} − min_x #{c ∈ J : H-div}.
  - deficit(kP + r) = deficit(r), because both terms grow by exactly k·#{H-divisible numbers per period}.
  - Lemma H says deficit(L) ≤ s(L), where s(L) = #{u ≤ L : H-div, P⁺(u) < p}, and s never decreases.
  - So the cases L < P imply all L. The direct check up to 3P for small P confirms this.
- **Tightest cases.**
  - No pair (H, L) with a positive right side gives equality.
  - Largest RHS/LHS_min: 0.908, at H = {3, 5, 7, 11, 13}, p = 17.
  - Largest fraction of the allowance used, deficit(L)/s(L), among cases with a positive right side: **0.20**, at H = {2, 5, 7, 11, 13}, p = 17, L = 35 (RHS = 1, from u = 34).

**`lemmaH_adv.py` → `lemmaH_adv_1.log` and `lemmaH_adv_2.log`.** (`lemmaH_adv_0.log` is a 20-second trial.)
- **Purpose.** Sets H whose product is too large for the periodic exhaustion.
- **Sets tried:** all primes below p, for p ≤ 300; bands (lo, hi] with hi − lo ≤ 250; random subsets of up to 40 primes below 300; odd primes, or primes above 3, below p. L goes up to 6·10⁴.
- **Method.** A window is described by offsets o_q; by CRT every tuple of offsets occurs for some x. The window count is minimised by exact coordinate descent, starting from random offsets and from [1, L].
- **Result.** Run 1: 28,407 instances. Run 2: 27,283 instances. **0 failures** in both.
- **Tightest cases.**
  - Smallest slack with a positive right side: 5, at H = {2, 3}, L = 10 (minimum 6, RHS 1).
  - Largest fraction of the allowance used with a positive right side (run 2): **0.201**, for the 26 primes 5..107, L = 550 (minimum found 315, RHS 1, deficit 79 out of an allowance of 393).
  - Run 1's "deficit/s" line (0.917) also counted instances with RHS = 0, where Lemma H holds trivially, so it is not meaningful. Run 2 restricts to RHS > 0. The same goes for the 2/3 printed in `lemmaH_exhaustive_p6000.log`.

**`lemmaH_steps.py` in modes small, random, bands and big → `lemmaH_steps_{small,random,bands,big}.log`.** These check Steps 1, 3 and 4 prime by prime, and build the **explicit injection** of Step 3.
- **Modes.**
  - small: every H ⊆ {primes < 32} with |H| ≤ 6 (1,485 sets), at every L ≤ 400. That is 594,000 instances and 2,712,138 checks of a triple (H, L, a), building 4,563,648 images.
  - random: 3,000 random sets H of up to 25 primes below 400, L ≤ 2·10⁵, with 161,859 images built.
  - bands: 14 bands and initial segments, L up to 3·10⁵.
  - big: 4 sets of up to 30 primes, L up to 10⁶, without building images.
- **What is checked.**
  - The Step 1 identity, and Λ ≤ U ([C4]).
  - m_a ≤ min(z₀, n_a) + U.
  - The **per-prime claim** min(z₀, n_a) + U(ℓ_a; Q_a) ≤ #{k ≤ L : P⁺(k) = a}.
  - |V_a| ≥ min(z₀, n_a) and |V(D)| ≥ m_D.
  - The images are distinct and ≤ L, with P⁺ = a and v_a = 1; kind (i) has at most one H-prime in k/a and kind (ii) at least two.
  - Step 4.
- **Result: 0 failures in every mode.**
- **Tightness.** The per-prime bound is attained with equality in 167,361 cases (small), 1,853 (random) and 263 (bands). Summed over a in the small mode, it uses 4,563,648 of the 33,505,846 available k.

**`lemmaH_step2.py 3000 6000` → `lemmaH_step2_3000.log`.** (`lemmaH_step2_300.log` is a trial run.)
- **Range.** All 390 sets with ∏H ≤ 3000, every L ≤ min(2∏H, 6000), and every x mod ∏H.
- **Step 2, prime by prime:** Z(J/a; Q_a) ≥ z₀ − m_a in 4.78·10⁹ cases (H, a, L, x), **0 failures**. Equality with a positive bound occurs in 1,552,306 triples (H, a, L), so Step 2 is often sharp.
- **Step 1 and the overall bound.** The Step 1 identity held in every window. The proof's bound Σ_a (z₀ − m_a) never exceeded the true minimum.
- **[C3] itself,** for every initial segment Q: 1.46·10⁹ windows, **0 failures**, equality in 162,511 cases.

### Proposition T

**`check_c2_global.py 1000000 30` → `check_c2_global_1000000_30.log`.**
- **What it checks.** The per-integer identity behind [C2], (w(n) − 1)⁺ = Σ_i ℓ(σ_{i−1}, z_{r_i}), for **every n ≤ 10⁶** and 30 weights. Also the j-th-copy formula on 60,000 sampled entries.
- **Result: 0 failures,** with exact dyadic arithmetic.
- **A floating-point artefact.** A first run with arbitrary floating-point weights showed two "failures" of size 1.7·10⁻⁹. They come from cancellation in a long global cumulative sum. That is why every later Proposition T run uses dyadic weights (multiples of 2⁻²⁰), for which float64 arithmetic is exact.

**`propT_check.py` → `propT_check_1100000_100000_210_4_0.log` and `propT_check_1110000_100000_210_5_1000000.log`.**
- **Runs.** Window starts x ∈ [0, 10⁵) in the first run and x ∈ [10⁶, 1.1·10⁶) in the second, both with exact dyadic weights. The earlier floating-point runs `…_210_2.log` and `…_210_3_1000000.log` also had 0 failures; they are superseded. `propT_check_60000_2000_14_1.log` is a trial run.
- **Weights.** 210 per run, of seven kinds: uniform random; grid values {0, 1/6, …, 1}; 0/1; constant t ∈ [0.5, 1]; step (1 below some y, t above); "near ½ and near 1"; bands. Supports go up to all primes ≤ N.
- **Windows.** Every M in {8, …, 200} ∪ {250, …, 5000} (203 values) and every one of the 10⁵ window starts: **4.26·10⁹ windows (weight, M, x) per run.**
- **What is checked.**
  - (∗) with the largest possible source set: all numbers ≤ M with Ω = 3, since any admissible S is a subset of it.
  - (w − 2)⁺ ≤ ℓ(z_{r₁}, z_{r₂}) for every source.
  - **Case A (A_p ≤ T(p, 2)) and Case B (B_p ≤ T(p, 1)) separately, for every p and every window.** That is 1.27·10¹⁰ checks in the first run and 1.23·10¹⁰ in the second.
  - [C2] on 1,050 windows per run.
- **Result: 0 failures in every category, in both runs.**
- **Tightest cases.**
  - (∗): LHS/RHS_min = 1/3, at M = 8 with z₂ = 1 (LHS = 1, RHS = 3).
  - Case A: ratio 2/3, at M = 12, p = 2 (two sources, 8 and 12, against ⌊12/4⌋ = 3).
  - Case B: ratio 3/7, at M = 42, p = 3 with z₂ = 1 (sources 6, 10, 14 against the 7 even elements of I/3).

**`propT_adv.py star|B` → `propT_adv_star_1.log` and `propT_adv_B_2.log`.** (`propT_adv_star_0.log` is a 30-second trial.)
- **Purpose.** An adversarial search for weights and windows that make (∗), or Case B for a single p, tight.
- **Window model.** Windows at arbitrary positions are given by CRT offsets: o_q mod q^E for q ≤ √M, o_q mod q for larger q ≤ M, and z = 0 above M. For weights supported on primes ≤ M, this model dominates every real window.
- **Search.** It alternates two exact steps. Coordinate descent on the offsets minimises the right side. Coordinate ascent on z, over a 21-point grid plus local moves, maximises LHS/RHS. M takes 20 values from 8 to 200.
- **Results.**
  - (∗): 9,651 runs in 600 s, best ratio **1/3** (M = 8, z₂ = 1).
  - Case B: 54,028 runs in 600 s, best ratio **0.4** (M = 30, p = 3, z₂ = 1). The value 3/7 at M = 42 was not in this run's list of M.
  - No ratio came near 1.

**`g_small.py` → `g_small_3_16_20.log`, `g_small_4_16_16.log` and `g_small_4_30_40.log`.**
- **What it checks.** The final statement g(A, x) < 2n + π(Y − 1). g is computed exactly by a DP over the prime-exponent demands.
- **Range.** All A ⊆ [2, M] with max A = M and every element with Ω ≤ 3, for n ≤ 4, M ≤ 30 and x < 40. That is 834,120 instances, plus 9,380 and 23,520 in the smaller runs.
- **Result: 0 violations.**
- **This is only a sanity check.** For such small n the bound (3, 7, 10, 13 for n = 1, 2, 3, 4) is far from tight; the largest g found was n.

## 7. What I could not check

- **The cited results.** I took [C1] to [C5] as given, as instructed. I checked that they say what the note says. As by-products I tested [C3], [C4] (Λ ≤ U) and [C5] (the injection) numerically in the ranges above. I did not re-referee Theorem D, Lemmas 9.8, 9.12 and 9.13, or the LP rounding in Theorem R.
- **Exhaustive range for Lemma H.** The checks over every window stop at ∏H ≤ 20,000 for Lemma H itself (all L), and at ∏H ≤ 3,000 for Step 2 and [C3]. Beyond that the searches are heuristic: coordinate descent on CRT offsets, and real windows with x < 1.1·10⁶.
- **Range of the (∗) searches.** They cover M ≤ 5,000 on real windows and M ≤ 200 in the offset model. They are not exhaustive over weights: the weight space is continuous, and I used random, structured and optimised weights.
- **No formal verification.** There is no machine-checked proof. The final bound on g was checked only on tiny instances, where it is far from tight.
- **The O-constant.** The constant in O(n/log n) is not made explicit in the text, and I did not compute one.
