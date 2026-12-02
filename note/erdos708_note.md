# Erdős Problem #708: g(n) ≤ 2n for n ≤ 24, the threshold-2 hinge inequality for 0/1 weights, sets with at most three prime factors, and a counterexample to a matching statement

*Working note, begun 10 November 2026. Status: partial results. The problem is still open and no prize is claimed.*

> **Status as of 17 November 2026.** Produced with an AI system (Claude). No human mathematician has read any of this note. "Refereed" below means a pass by an independent AI referee agent with its own code, given the text but no verdict; it is not a substitute for a human check. Erdős's question (g(n) ≤ (2 + o(1))n, or g(n) ≤ 2n) remains open.
>
> **New, refereed by AI.**
> * Theorem S″: g(n) ≤ 2n for every n ≤ 24 (Section 7). Each part has had at least one pass; the last part (7.5, 19 ≤ n ≤ 24) has had two. Checked by computer in every window for M ≤ 75 and in about 650 million further windows.
> * Lemma M (Section 6): a one-missing-prime matching gives g(A, x) ≤ 2n. One pass.
> * Theorems D and E (Section 9.7): the hinge inequality with threshold 2 holds for every 0/1 weight, i.e. for every set of primes. One pass (referee 10). Earlier steps toward it, Theorem R′, Lemma 9.1 and Theorem A (9.1–9.3) and Theorem C (9.6), have had one pass each.
> * Lemma 9.24 and Proposition 9.25 (Section 9.10): g(A, x) < 2n + π(Y − 1) = 2n + O(n / log n) whenever the elements of A with all prime factors below Y have at most three prime factors counted with multiplicity. One pass (referee 16).
> * Theorem G (Section 9.9): Statement (M) implies the threshold-2 hinge inequality for every weight, with multiplicity. One pass (referee 12). Its hypothesis is false in general (see below), so it is a correct implication with a false hypothesis.
>
> **New, not refereed.**
> * Theorems H and H′ (Section 9.9): Statement (M) holds for every prime p ≤ 17, so the threshold-2 hinge inequality holds for every weight supported on the primes up to 17. Not refereed: referee 18 was started on 17 November 2026 but stopped without a report; its partial code and logs are in `working_archive/referee18/`.
> * Sections 9.4, 9.5 and 9.8, and the remaining material of 9.9, are supported by computation only; see the status line of each.
>
> **Negative results.**
> * Statement (M) is false: for p = 113 at L = 3·10¹⁸ (exact count; reproduced exactly by referee 17 with its own code), and also for p = 101 and p = 151 at L = 10¹⁹ (exact counts, not refereed). See the remark after Statement (M) in 9.9.
> * The restricted form of (M) that the application to Erdős's question would need fails as well (one pass, referee 17, with repairs applied). That the share of unplaceable sources grows toward 100% rests on a model checked against exact values and on model-free lower bounds at a few cases; it is not proved.
>
> **Not new.**
> * Theorem R and Corollaries 1 and 2 (Sections 2–3) are anticipated by Ziming Wang's work of 21 October 2026; they were found independently here. See the priority remark in Section 2. Wang also states that when the sources use at most five primes in total, the fractional cost is at most 2n and the integer cost at most 2n + 4.
> * The decomposition behind Theorem D is essentially the recurrence of Costello and Watts for primorials (arXiv:1208.5342). The closed form for an arbitrary set of primes was not found there. See the remark after Theorem D.

## 1. The problem and where it stood

For a set A of n integers, all at least 2, with largest element M, and an integer x ≥ 0, let I = {x+1, …, x+M} and let g(A, x) be the least size of a set B ⊆ I with ∏A | ∏B. Put g(n) = max g(A, x) over all such A and x.

Erdős and Surányi (1959) proved g(n) ≥ (2 − o(1))n. Erdős (1992, $100) asked whether g(n) ≤ (2 + o(1))n, or even g(n) ≤ 2n. This is [Erdős Problem #708](https://www.erdosproblems.com/708).

On 10 November 2026 the only upper bounds I could find were in H. Chen's 2026 paper and repository ([chy4pro/erdos-708-explicit-upper-bounds](https://github.com/chy4pro/erdos-708-explicit-upper-bounds), read on 10 November 2026). Ziming Wang's work, found on 12 November, is discussed in Section 2. Chen's route is:

* **Hinge inequality (H_c).** For every completely additive w = Σ_p z_p v_p with 0 ≤ z_p ≤ 1, every m ≥ 1 and every window I of m consecutive positive integers,
  Σ_{k ≤ m} (w(k) − c)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺.
* (H_c) is proved there for c = 97/10 (checked in Lean) and for c = 56501/6400 ≈ 8.83 (refereed, not formalised). It fails for every c < 2. The case c = 2 is that paper's Conjecture 7.1 and is open.
* **Their reduction:** (H_c) ⟹ g(n) ≤ ⌈cn⌉ + 2n, and asymptotically (c + 1 + o(1))n. This gives the published g(n) ≤ 12n and g(n) ≤ 11n. The paper notes that this reduction cannot go below 4n even if (H_2) is true, and that the LP it rounds has a linear integrality gap.

## 2. Result (not new: anticipated by Wang)

**Priority first.** Theorem R and Corollaries 1 and 2 below are not new. Ziming Wang's work of 21 October 2026 already contains them (see the priority remark at the end of this section). I found them independently and learned of Wang's work afterwards. They are kept here because the later sections use the sharper form of Section 9.1 and the reduction to a single weight in the proof of Theorem R.

**Theorem R.** Let c ≥ 2 be real and assume (H_c). Let n ≥ 1 and let Y ≥ 3 be an integer with Y − π(Y − 1) ≥ cn. Then

  g(n) < cn + π(Y − 1).

Since the least such Y is (1 + o(1))cn, this gives **g(n) ≤ cn + O(n / log n)**.

So the leading constant drops from c + 1 to c: the rounding loss is of lower order.

**Corollary 1 (unconditional, given the Lean-checked threshold 97/10).** g(n) ≤ 9.7n + O(n / log n). Explicitly the bound of Theorem R is below 12n for every n ≥ 40.

**Corollary 2 (given the refereed threshold 56501/6400).** g(n) ≤ 8.83n + O(n / log n), and the bound is below 11n for every n ≥ 35.

**Corollary 3.** The threshold-2 hinge inequality (H_2) implies g(n) < 2n + π(Y − 1) = (2 + o(1))n, which is Erdős's question in the affirmative. So Erdős's (2 + o(1))n now follows from one inequality about additive functions on intervals; the reduction loses only the lower-order term π(Y − 1) ≈ 2n / ln n. Since (H_c) fails for c < 2, threshold 2 is also the best this route could ever use.

The corollaries inherit whatever status the hinge thresholds have; I did not re-verify those proofs.

**Priority (added 12 November 2026): Theorem R and Corollaries 1 and 2 are not new.** Ziming Wang's repository `science-prince/erdos-708-interval-divisor-covers` (version 1.0.0, 21 October 2026; AI-assisted, not peer reviewed) states g(n) ≤ min{10n, ⌈cn⌉ + π(⌈cn⌉) − 1} with c = 56501/6400, hence g(n) ≤ 8.83n + O(n / log n). The step from c + 1 to c is already there, and its 10n for every n is stronger than the explicit ranges of Corollaries 1 and 2. According to the literature search that found it (`attackD_lit/NOTES.md`), Wang also has a "raw" transference theorem for constants ≥ 2 from which Corollary 3 follows, with a lower-order term π(2K_n) slightly larger than the π(Y − 1) here. Theorem R was found independently, and any write-up must cite Wang's work. The bound was confirmed on the repository page on 12 November 2026; the exact statements of Wang's theorems were read only by the search agent.

## 3. Proof of Theorem R

Fix A with |A| = n, M = max A, x ≥ 0, I = {x+1, …, x+M}, and an integer Y ≥ 3 with Y − π(Y − 1) ≥ cn. Write P⁺(a) for the largest prime factor of a, and N_I(d) for the number of multiples of d in I. Two standard facts: N_I(d) ≥ ⌊M/d⌋ for every d ≥ 1, and ∏_{b ∈ I} b is divisible by M!.

Split A = S ∪ T with

  T = {a ∈ A : P⁺(a) ≥ Y},  S = A ∖ T,  s = |S|, t = |T|.

**Step 1: the smooth part S, by linear programming.** If S is empty put B_S = ∅. Otherwise let 𝒫 be the set of primes dividing ∏S (all are < Y), R_p = Σ_{a ∈ S} v_p(a), and

  τ* = min { Σ_{b ∈ I} y_b : Σ_{b ∈ I} v_p(b) y_b ≥ R_p for p ∈ 𝒫, 0 ≤ y_b ≤ 1 }.

This is feasible (y ≡ 1), because ∏S | M! | ∏I.

*Duality.* By LP duality (the primal is feasible and bounded), τ* = max over z ≥ 0 of Σ_{a ∈ S} w_z(a) − Σ_{b ∈ I} (w_z(b) − 1)⁺, where w_z = Σ_{p ∈ 𝒫} z_p v_p, and the maximum is attained. It is attained with all z_p ≤ 1: with the other coordinates fixed, the objective is affine in z_p on [1, ∞), because every multiple b of p then has w_z(b) ≥ 1, and its slope is R_p − Σ_{b ∈ I} v_p(b) ≤ 0. So any coordinate above 1 can be lowered to 1 without loss, one at a time. The inequality R_p ≤ Σ_{b ∈ I} v_p(b) is just ∏S | ∏I; it does not need the window length to equal max S. (This is the duality lemma in the "conditional linear bound" section of Chen's paper.)

*Value.* For that z, since S ⊆ [1, M] and I has length M, (H_c) with m = M gives
  Σ_{a ∈ S} w_z(a) ≤ cs + Σ_{k ≤ M} (w_z(k) − c)⁺ ≤ cs + Σ_{b ∈ I} (w_z(b) − 1)⁺,
so τ* ≤ cs.

*Rounding.* Let y* be an optimal vertex and B_S = {b : y*_b > 0}. Then ∏S | ∏B_S. A vertex is fixed by M independent tight constraints, of which at most |𝒫| are covering constraints, so at most |𝒫| coordinates are fractional, and |B_S| − τ* = Σ_{fractional b} (1 − y*_b) < |𝒫| when there is a fractional coordinate, and is 0 otherwise. Since 𝒫 is nonempty and |𝒫| ≤ π(Y − 1), for S ≠ ∅ we get

  |B_S| < cs + π(Y − 1).  (1)

**Step 2: the part T, two elements each.** For a ∈ T put p_a = P⁺(a) ≥ Y and m_a = a / p_a.

*β.* For a prime p ≥ Y let T_p = {a ∈ T : p_a = p}. These are distinct multiples of p in [1, M], so |T_p| ≤ ⌊M/p⌋ ≤ N_I(p). Choose an injection β_p from T_p into the multiples of p in I, and set β(a) = β_{p_a}(a). (β(a) = β(a′) is allowed when p_a ≠ p_{a′}, and β(a) may lie in B_S.)

*γ.* Go through T in any order. For a with m_a > 1 choose γ(a), a multiple of m_a in I that lies outside B_S, outside β(T), and differs from every γ chosen earlier. The excluded set has at most |B_S| + t + (t − 1) elements, while N_I(m_a) ≥ ⌊M/m_a⌋ ≥ a/m_a = p_a ≥ Y (a/m_a is an integer and M ≥ a). If S ≠ ∅, then by (1) and c ≥ 2, |B_S| + 2t < cs + π(Y − 1) + 2t ≤ cn + π(Y − 1) ≤ Y. If S = ∅, then |B_S| + 2t = 2n ≤ cn ≤ Y. Either way |B_S| + 2t − 1 < Y, so a valid choice exists.

**Step 3: B = B_S ∪ β(T) ∪ γ(T) works.** Let Γ be the set of chosen γ's; it is disjoint from B_S ∪ β(T) and the γ(a) are distinct. Fix a prime q.

* If q < Y: no p_a equals q, so the demand is Σ_{a ∈ S} v_q(a) + Σ_{a ∈ T} v_q(m_a). B_S supplies at least the first sum and the disjoint set Γ supplies at least the second, because m_a | γ(a).
* If q ≥ Y: elements of S contribute nothing, and the demand is Σ_{a ∈ T} v_q(m_a) + |T_q|. Γ supplies the first sum. The |T_q| elements β(a), a ∈ T_q, are distinct, divisible by q, and not in Γ, so they supply the second.

Hence ∏A | ∏B and |B| ≤ |B_S| + 2t. If S ≠ ∅, (1) gives

  |B| < cs + π(Y − 1) + 2t ≤ cn + π(Y − 1).

If S = ∅, then |B| ≤ 2n ≤ cn < cn + π(Y − 1), since π(Y − 1) ≥ 1 for Y ≥ 3. ∎

**Why this avoids the linear integrality gap.** The gap instances in Chen's paper (n large primes, each with one highly divisible multiple) consist entirely of elements with a large prime factor. Here such elements never enter the LP. They cost two interval elements each by a direct argument, and only primes below Y ≈ cn, of which there are O(n / log n), are ever rounded.

**Explicit corollaries.** By Rosser–Schoenfeld, π(u) < 1.25506 u / ln u for u > 1. The function u(1 − 1.25506 / ln u) is increasing for u ≥ 10⁵, and π(Y − 1) ≤ π(Y).
For c = 97/10 and n ≥ 10⁵ take Y = ⌈10.8n⌉ ≥ 1.08·10⁶: Y − π(Y − 1) ≥ Y − π(Y) > 10.8n (1 − 1.25506 / ln(1.08·10⁶)) > 9.82n ≥ cn, and the bound is < 9.7n + 1.25506 · (10.8n + 1) / 13.89 < 10.7n. For 40 ≤ n ≤ 10⁵ the inequality bound < 12n is checked directly by `bound_table.py`.
For c = 56501/6400 and n ≥ 10⁵ take Y = ⌈9.9n⌉: in the same way Y − π(Y − 1) > 8.99n ≥ cn and the bound is < 9.75n. For 35 ≤ n ≤ 10⁵ the inequality bound < 11n is checked by the same script.

## 4. Computational checks

Everything below uses exact integer arithmetic for the divisibility claims. Floating point appears only inside the LP solver, and each solver output is re-verified exactly.

* `lib708.py`: valuations, the cover LP, an exact MILP for g(A, x), and `hybrid_cover`, which carries out Steps 1–3.
* `test_hybrid.py`: 868 instances (random sets with random CRT windows, smooth sets, windows with a highly divisible centre, Erdős–Surányi families with pair and triple products). On every instance the constructed B satisfies ∏A | ∏B, |B| ≤ |B_S| + 2|T|, and |B_S| < τ* + |𝒫|. On the 450 smallest instances |B| was also compared with the exact optimum.
* `test_hybrid_mixed.py`: 180 further runs on mixed instances (Erdős–Surányi products together with random integers, large primes and their doubles, centred windows) with Y forced to several values, so that S and T are both nonempty in 120 of them. Same assertions, plus: whenever Y ≥ |B_S| + 2|T| the fresh choices of Step 2 never fail.
* `bound_table.py`: the explicit bound for n ≤ 10⁵.

The table gives the largest value of g(n) that Theorem R allows, ⌈cn + π(Y − 1)⌉ − 1 with the least admissible Y, as a multiple of n.

| n | c = 97/10 | c = 56501/6400 | c = 2 (conjectural) |
|---|---|---|---|
| 100 | 11.60n | 10.59n | 2.53n |
| 1,000 | 11.04n | 10.06n | 2.35n |
| 10,000 | 10.72n | 9.77n | 2.25n |
| 100,000 | 10.52n | 9.58n | 2.20n |

The lower-order term decays only like 1/log n, so the gain over 12n and 11n is modest at practical sizes.

## 5. A second sufficient condition: fractional split assignment

Chen's paper states a "split assignment" conjecture: every a ∈ A can be written as a product of two coprime parts (one may be 1), and each part d placed on a multiple β(d) ∈ I, so that for every b ∈ I and prime p the parts placed on b have total p-valuation at most v_p(b). That implies g(n) ≤ 2n.

**Remark (not refereed).** The *fractional* version is already enough for Erdős's question. Say (A, I) has a fractional split assignment if each a can choose a probability distribution over (split into two coprime parts, placement of each part on one of its multiples in I) such that for all b and p the expected total p-valuation placed on b is at most v_p(b). Write u(a, d, b) for the probability that a places the part d on b. Put

  y_b = max over p | b of [Σ_{a, d : p | d} u(a, d, b) v_p(d)] / v_p(b).

Then 0 ≤ y_b ≤ 1, Σ_b y_b v_p(b) ≥ Σ_a v_p(a) for every p, and y_b ≤ Σ_{a, d} u(a, d, b) because v_p(d) ≤ v_p(b) whenever d | b. So Σ_b y_b ≤ 2|A| and τ* ≤ 2|A|. Using this in place of (H_2) in Step 1 gives: *if every set of Y-smooth integers has a fractional split assignment in every window of length at least its maximum, then g(n) ≤ 2n + π(Y − 1) = (2 + o(1))n.*

Experiments (`split_assign.py`, `split_assign_big.py`, `split_assign_int.py`, `aligned_test.py`):

* The fractional statement held for A = {2, …, M} in every window tested, including windows chosen so that the supply of every prime is exactly the demand (no slack at all), for M up to 1050 (458 windows).
* The integral statement held on the same kind of instance for 30 ≤ M ≤ 66 (148 windows).
* Restricting each part to its "aligned" multiple x + a − (x mod d) fails in most instances, so any proof has to use the freedom in choosing multiples.

This is evidence, not proof. It does suggest the fractional statement is the right target: it is a transport problem with one coupling constraint, and it has no integrality issue.

## 6. A simpler and stronger statement: one-missing-prime matchings

This section came out of a direct attack on the full conjecture. It does not prove it, but it replaces the hinge inequality by a plain bipartite matching question. That question passed every test I ran, and it yields a proof of g(n) ≤ 2n for small n (Section 7). Its strongest form, for all of {2, …, M} at once, is known to break at M = 3241 in one specially constructed window (see "Why this is not a theorem").

**Definition.** For k ≥ 2 and a window element b, write k ~ b if k / gcd(k, b) is 1 or a prime. Equivalently, b is a multiple of k/p for some prime p | k: the element b contains all of k except at most one prime factor. Let Γ(A, I) be the bipartite graph of this relation between A and I.

**Lemma M (matching gives 2n).** If μ : A → I is injective with a ~ μ(a) for every a ∈ A, then there is B ⊆ I with |B| ≤ 2|A| and ∏A | ∏B. More generally, if μ is only defined on A′ ⊆ A, then g(A, x) ≤ 2|A′| + Σ_{a ∉ A′} Ω(a) ≤ 2n + (n − |A′|) log₂ M.

Here I has length M = max A; any length at least max A works.

*Proof.* Put g_a = gcd(a, μ(a)). For a prime p the window has Σ_{b ∈ I} v_p(b) ≥ v_p(M!) ≥ Σ_{a ∈ A} v_p(a) units of p: the first inequality because (x+1)⋯(x+M)/M! is a binomial coefficient, the second because A consists of distinct integers in [2, M], so ∏A | M!. The parts g_a use v_p(g_a) ≤ v_p(μ(a)) units at the distinct elements μ(a). What is still owed at p is r_p = Σ_a (v_p(a) − v_p(g_a)), which is the number of a whose missing prime is p. What is still free at p is Σ_b v_p(b) − Σ_a v_p(g_a) ≥ r_p. So the r_p missing units can be placed on free units, one unit each. Let B be μ(A) together with every element that receives a unit. Then B supplies every prime in full, and |B| ≤ |A| + Σ_p r_p ≤ 2|A|. For unmatched elements place all Ω(a) units the same way. ∎

The point is that nothing has to be coordinated across primes: each number needs one host for all but one of its prime factors, and the single leftover primes always fit by counting.

**Consequences of a saturating matching.**

* g(A, x) ≤ 2n, the strong form of Erdős's question, for that A and window, with no linear programming.
* If the matching saturates A = {2, …, M}: the hinge inequality (H_2) for that window and every weight. With 0 ≤ z_p ≤ 1 we have w(μ(k)) ≥ w(gcd(k, μ(k))) ≥ w(k) − 1, so Σ_{k ≤ M} (w(k) − 2)⁺ ≤ Σ_k (w(μ(k)) − 1)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺ by injectivity. (It is enough that A contains every k ≤ M with at least three prime factors.)
* Since Γ(A, I) ⊆ Γ({2, …, M}, I), one matching of all of {2, …, M} into a window settles every A with max A = M in that window at once. Primes are adjacent to every element, so only composites need checking.

**Corollary G (greedy).** For a ∈ A let h(a) = max over primes p | a of ⌊pM/a⌋, a lower bound for the degree of a. If #{a ∈ A : h(a) ≤ t} ≤ t for every t ≥ 1, then g(A, x) ≤ 2n. In particular this holds when every element of A has a prime factor at least n. (Order A by increasing h; the condition gives h(a_i) ≥ i, so the i-th element always has an unused neighbour.)

**Evidence** (`gamma1.py`, `gamma1_exhaustive.py`, `gamma1_exh_par.py`, `gamma1_battery.py`, `gamma1_variants.py`, `surplus_test.py`):

* *Exhaustive.* For every M ≤ 22 and every window (all residues of x modulo lcm(1, …, M), about 958 million windows) Γ({2, …, M}, I) has a matching saturating {2, …, M}. Hence g(A, x) ≤ 2|A| for every A with max A ≤ 22 and every x, and (H_2) holds for every window of length at most 22 and every weight. Neighbourhoods depend only on x modulo the facets k/p, so far fewer windows suffice; with that reduction `small_violators.py` confirms the same for every M ≤ 30 (1,884,960 windows for M from 23 to 30), and a referee's independent code for every M ≤ 33.
* *Greedy-sieve windows* (`sieve_windows.py`). These are built to be as hostile as possible: for each prime, the residue class is chosen to leave the most window elements free of small primes, or to pile multiples onto the same elements. In 36 such windows with M up to 2500 the matching still saturated {2, …, M}, and also the M/2 composites with the fewest neighbours. The count of elements with no prime factor at most M/2 reached 350 at M = 2500, where 368 = π(M) + 1 is the most a full matching can tolerate.
* *Sampled.* No failure in 1,388 further windows with M up to 4000: random residues, windows with exactly tight supply, windows with one or two highly divisible centres at random positions, and partial centres.
* *Robust form.* In 540 sampled windows (M up to 500) any single window element can be the one left unused.
* *What is needed.* Restricting each k to the aligned multiple of its facets fails badly (about a quarter of the composites unmatched). Using only the facet with the largest prime removed almost works (deficiency 0 except 7 to 9 in centred windows at M = 2000). Using only the smallest prime fails in generic windows. All facets together never failed.

**Why this is not a theorem.** The exact statement "a saturating matching of {2, …, M} always exists" is false. A composite k can only be matched to a window element with a prime factor at most M/2, so Hall's condition for the set of all composites needs at most π(M) + 1 window elements free of such primes. Dense admissible tuples violate this. According to Engelsma's tables (as quoted in Holt, arXiv:2605.19165, where it appears as an admissible constellation of 458 gaps and span 3240, i.e. 459 integers; I did not verify the tuple) there is an admissible 459-tuple of span 3240, while π(3241) = 457, so some window of length M = 3241 has 459 > 458 such elements and the full matching fails there by at least one. In general the Hensley–Richards bound ρ*(y) − π(y) ≫ y / log² y gives failures for all large M. None of my sampled windows was of this kind; the greedy-sieve windows above only reached 350 of 368. This obstruction is small (at most about M / log M elements) and concerns the Hall set of all composites, hence only sets A that fill almost the whole window, where g(A, x) ≤ M ≤ 2n is trivial anyway. I have not shown that there are no other obstructions. It does show that Hall's condition for this graph encodes sieve-type information: if every window of length M had deficiency at most D(M), then every interval of length M would contain at most π(M) + 1 + D(M) integers free of primes ≤ M/2, so D(M) ≤ (1 − δ) M / log M would already improve the constant 2 in the Brun–Titchmarsh bound, a well-known open problem. Nothing of this kind is implied for sets with n ≤ M/2. For sets with n ≤ M/2 I found no such obstruction and no failure, and I also found no proof. An induction on M reduces to showing that a tight set cannot swallow all multiples of M/p for every prime p | M; I could not close that step. A second reduction: if the paths formed by consecutive multiples of the chosen facets make a graph with few independent cycles, Hall's condition follows, and every cycle is an arithmetic coincidence between facets. I could not bound the number of such coincidences in general either.

**What would finish the problem.** By Lemma M, g(n) ≤ 2n + log₂(8n³) · d(n), where d(n) is the largest Hall deficiency of Γ(A, I) over all windows and all A with |A| = n and 2n < max A < 8n³. (If max A ≤ 2n then B = I gives g ≤ 2n, and if max A ≥ 8n³ Chen's theorem gives 2n.) So d(n) = o(n / log n) gives Erdős's (2 + o(1))n, and d(n) = 0 gives 2n. The restriction max A > 2n keeps the sieve obstruction above out of d(n).

## 7. The strong form for n ≤ 24

**Theorem S.** For every set A of n ≤ 24 integers ≥ 2 with largest element M, and every x ≥ 0, the graph Γ(A, I) on I = {x+1, …, x+M} has a matching saturating A. Hence **g(n) ≤ 2n for every n ≤ 24**.

With the lower bounds g(4) ≥ 5 and g(5) ≥ 6 from Chen's paper this gives 5 ≤ g(4) ≤ 8 and 6 ≤ g(5) ≤ 10. The best earlier upper bounds I know for these n come from the general bounds there and are 28 or more.

The proof has two parts. Sets of numbers whose prime factors are at most 11 can always be matched, in every window, whatever their size (Lemma Sm, Section 7.1). And a failure of Hall's condition among at most 24 numbers can only involve such numbers. For n ≤ 14 the second part takes a few lines (Section 7.2). For 15 ≤ n ≤ 18 a failure could in principle contain one multiple of 13, and excluding it takes a case analysis (Section 7.3). For 19 ≤ n ≤ 24 multiples of 13, 17 and 19 have to be excluded, by a different and more systematic argument (Section 7.5, which also covers 15 to 18 again). The parts were written and refereed in that order. Sections 7.1 to 7.4 have had one referee pass each; Section 7.5, the longest, has had two.

### 7.1 Sets of smooth numbers always match

**Lemma Sm.** Let X be a finite set of integers ≥ 2 all of whose prime factors lie in {2, 3, 5, 7, 11}, and let W be a set of consecutive positive integers with |W| ≥ max X. Then there is an injection μ : X → W with k ~ μ(k) for every k ∈ X.

Note that there is no restriction on |X| or on max X.

*Notation.* p₁, …, p₅ = 2, 3, 5, 7, 11. For 0 ≤ i ≤ 5 put Q_i = p₁ ⋯ p_i (Q₀ = 1) and R_i = {p_{i+1}, …, p₅}. Let s_i(L) be the number of integers in [2, L] all of whose prime factors lie in R_i, and let m_i(L) be the least number of integers coprime to Q_i among L consecutive integers.

*Counting fact C.* s_i(L) ≤ m_i(L) for 0 ≤ i ≤ 4 and every L ≥ 1.

*Proof of C.* m_i is non-decreasing in L, and m_i(L) = φ(Q_i)⌊L/Q_i⌋ + m_i(L mod Q_i), because L consecutive integers split into ⌊L/Q_i⌋ full periods and a run of length L mod Q_i. s_i is constant between consecutive R_i-smooth numbers. So it suffices to check the inequality at each R_i-smooth L. For L ≤ 2³² this is a finite computation (`smooth_lemma.py`; 17,194 values of L at level 0, and 2,182, 350, 63, 9 at levels 1 to 4). For L ≥ 2³², with t = ⌊log₂ L⌋ ≥ 32: s_i(L) ≤ ∏_p (1 + ⌊log_p L⌋) ≤ (1 + t)⁵ ≤ 2^t / 5 ≤ L/5, since 33⁵ < 2³²/5 and ((t+2)/(t+1))⁵ < 2; and m_i(L) ≥ φ(Q_i)(L/Q_i − 1) ≥ (8/35)L − 48 ≥ L/5. ∎

There is no slack to spare: equality occurs, for example, at L = p_{i+1} for i = 1, …, 4 (among 3, 5, 7, 11 consecutive integers there is always one coprime to 2, 6, 30, 210 respectively, and sometimes only one). The referee found that all cases of equality have L ≤ 13.

*Proof of Lemma Sm.* For 0 ≤ i ≤ 5 let S_i be the statement: for every finite set X of integers ≥ 2 with all prime factors in R_i, and every set W of consecutive positive integers with |W| ≥ max X, there is an injection μ : X → W with k ~ μ(k) and gcd(μ(k), Q_i) = 1 for all k ∈ X. Then S₀ is the lemma, and S₅ is trivial because X is empty. The proof is a double induction: downward on i, and for fixed i a strong induction on max X, over all windows W at once. So when proving S_i for a set X we may use S_{i+1} in full, and S_i for every set with a smaller maximum. The case X = ∅ is trivial. Let p = p_{i+1} and partition X into

* X₁ = {k ∈ X : p | k, k ≠ p},
* X₂ = {k ∈ X : p ∤ k, k composite},
* X₃ = the primes in X.

*X₁.* The set X₁/p = {k/p : k ∈ X₁} consists of integers ≥ 2 with prime factors in R_i, and its maximum is at most (max X)/p < max X. The set W/p = {j : pj ∈ W} is a set of consecutive positive integers with at least ⌊|W|/p⌋ ≥ ⌊(max X)/p⌋ ≥ max(X₁/p) elements. By induction there is an injection ν : X₁/p → W/p with k/p ~ ν(k/p) and ν(k/p) coprime to Q_i. Put μ(k) = p·ν(k/p). Then gcd(k, μ(k)) = p·gcd(k/p, ν(k/p)), so k/gcd(k, μ(k)) = (k/p)/gcd(k/p, ν(k/p)) is 1 or a prime; μ(k) is coprime to Q_i and divisible by p.

*X₂.* Its elements have all prime factors in R_{i+1}, so S_{i+1} gives an injection into elements of W coprime to Q_{i+1} = Q_i p. These are coprime to Q_i and not divisible by p, so they are distinct from the values used for X₁.

*X₃.* A prime is adjacent to every element of W. All values used so far are distinct elements of W coprime to Q_i, and by fact C

 |X| ≤ s_i(max X) ≤ m_i(max X) ≤ m_i(|W|) ≤ #{b ∈ W : gcd(b, Q_i) = 1}.

So at least |X₃| elements of W coprime to Q_i are still unused, and the primes take those. ∎

In words: write the prime factors of k in increasing order with multiplicity, k = r₁ r₂ ⋯ r_t. Then k is sent to a multiple of r₁ ⋯ r_{t−1} = k/P⁺(k) which, at every prime below r_{t−1}, has exactly the same valuation as k. Elements that are separated at some level of the induction can never collide, and within one level the count of candidates always beats the count of elements.

**Lemma Sm⁺.** In Lemma Sm the injection can be chosen so that, in addition, μ(k) is a multiple of k/P⁺(k) for every k ∈ X.

*Proof.* This does not follow from the statement of Lemma Sm, only from its proof: add "and μ(k) is a multiple of k/P⁺(k)" to each statement S_i and run the same induction. For k ∈ X₁, μ(k) = p·ν(k/p) and ν(k/p) is a multiple of (k/p)/P⁺(k/p); k/p ≥ 2 has all its prime factors at least p, so P⁺(k/p) = P⁺(k). For k ∈ X₂ it holds by S_{i+1}. For a prime k, k/P⁺(k) = 1. ∎

**Corollary Sm (sets of any size).** Let A be a finite set of integers ≥ 2 with largest element M, and suppose every element of A either is 11-smooth or has at least |A| neighbours in I (for instance a prime factor p with ⌊pM/a⌋ ≥ |A|; in particular any prime factor p ≥ |A|). Then Γ(A, I) has a matching saturating A, and g(A, x) ≤ 2|A|.

*Proof.* Match the 11-smooth elements by Lemma Sm. Then add the remaining elements one at a time: each has at least |A| neighbours and fewer than |A| window elements are in use. Lemma M gives the bound. ∎

So for every n the only sets that can still violate g(A, x) ≤ 2n by this method contain an element whose largest prime factor is between 13 and n and which has fewer than n neighbours. (This corollary is immediate from results refereed above, but was added after those referee passes.)

### 7.2 Proof of Theorem S for n ≤ 14

Let M = max A. By Hall's theorem and Lemma M it suffices to show |N(X)| ≥ |X| for every X ⊆ A. Suppose not: |X| = j ≤ 14 and H = N(X) has h ≤ j − 1 ≤ 13 elements.

*Step 1 (facets).* For k ∈ X and a prime p | k put d = k/p and let 𝒜(d) be the set of multiples of d in I. It has at least ⌊M/d⌋ = ⌊pM/k⌋ ≥ p elements, and each of them is adjacent to k, so 𝒜(d) ⊆ H. Hence p ≤ h ≤ 13.

*Step 2 (no element is divisible by 13).* Suppose 13 | k₀ for some k₀ ∈ X and put δ = k₀/13. By step 1, 𝒜(δ) ⊆ H has at least 13 elements, so h = 13, H = 𝒜(δ), and ⌊M/δ⌋ ≤ 13, i.e. M < 14δ. Now take any k ∈ X and a prime p | k. 𝒜(k/p) contains two consecutive multiples of k/p, and both lie in H = 𝒜(δ), so their difference k/p is a multiple of δ. Hence k = δm with an integer m, 2 ≤ m ≤ M/δ < 14. So X ⊆ {2δ, 3δ, …, 13δ} and |X| ≤ 12 ≤ h, contradicting h < |X|.

*Step 3.* So every element of X has all its prime factors in {2, 3, 5, 7, 11}. Since |I| = M ≥ max X, Lemma Sm gives an injection μ : X → I with k ~ μ(k). Its image lies in N(X), so |N(X)| ≥ |X|, a contradiction. ∎

**The same argument in general.** Call a number s *good* if the statement of Lemma Sm holds for all finite sets of integers ≥ 2 with prime factors at most s. If s is good and p′ is the least prime above s, then steps 1 to 3 give a saturating matching, and so g(n) ≤ 2n, for every n ≤ p′ + 1. (Step 1 gives primes ≤ h ≤ p′, and step 2 with p′ in place of 13 excludes p′.) Lemma Sm says 11 is good, hence n ≤ 14. If 13 were good the range would be n ≤ 18 at once; Section 7.3 reaches n ≤ 18 without deciding whether 13 is good. If 17 were good the range would be n ≤ 20, and if 19, n ≤ 24; Section 7.5 reaches n ≤ 24 without deciding any of these. Not every s is good: by Section 6, and assuming the admissible tuple quoted there, the statement fails for s ≥ 1620 at M = 3241.

**Where the proof of Lemma Sm stops.** With the prime 13 added, the counting fact fails in exactly one place: at L = 13 for Q = 30, 210 and 2310, because 13 consecutive integers can contain only two integers coprime to 30, only one coprime to 210, and none coprime to 2310. (The referee checked this for every L ≤ 10⁶ and every smooth L ≤ 2⁶⁴, with the analogous tail bound beyond.) In terms of the matching, the induction can only fail in a sub-window of exactly 13 cofactors of some c, on the elements {7c, 11c, 13c}, {11c, 13c} or {13c} respectively; so it always involves an element 13c whose cofactor c has exactly 13 multiples in the window. This is a failure of the method, not of the statement: in the referee's 29,725 test windows with 13-smooth sets the induction failed 703 times and the true graph always had a full matching. Section 7.3 deals with multiples of 13 by a different argument, valid for sets of at most 18 numbers.

**Checks by computation.** `smooth_lemma.py` verifies fact C as described, and runs the construction of the proof on 3,000 instances (max X up to 200,000; X all 11-smooth numbers up to the bound or a random subset; windows at 0, random, and with a position divisible by high powers of the small primes), checking injectivity and the relation k ~ μ(k) exactly each time. `small_violators.py` searched every window of length 22 to 34 (4,435,200 windows) for a failure of Hall's condition among the 13-smooth composites with at most 13 neighbours, and found none. The exhaustive checks of Section 6 are independent of this proof and agree with it.

**Referee.** Sections 7.1 and 7.2 have had one independent AI referee pass (not a human), with its own code. Verdict: fact C, Lemma Sm, Theorem S and the general paragraph are correct; the repairs it asked for (a wrong remark about tight cases, a fuller statement of the induction, wording) are applied here. It recomputed fact C, ran its own implementation of the induction and a true-graph matching on about 150,000 windows (M up to 3·10⁶), checked the full set {2, …, M} in every window for every M ≤ 33, and tested Theorem S on 30,000 windows with M up to 10¹².

### 7.3 Proof of Theorem S for 15 ≤ n ≤ 18

Suppose the theorem fails. By Hall's theorem there is X ⊆ A with H = N(X) and h = |H| < |X| ≤ 18, so h ≤ 17. Only these two inequalities are used, so violators of every size are covered. P⁺(k) is the largest prime factor of k.

*Step 0 (no primes).* A prime in X is adjacent to all of I, so h = M. But X ⊆ {2, …, M} gives |X| ≤ M − 1 < h.

*Step 1 (facets).* For k ∈ X and a prime p | k, 𝒜(k/p) ⊆ H and it has at least p elements. So p ≤ h ≤ 17.

*Step 2 (no multiple of 17).* If 17 | k₁ ∈ X, put δ′ = k₁/17. Then 𝒜(δ′) ⊆ H has at least 17 elements, so h = 17, H = 𝒜(δ′) and M < 18δ′. For every k ∈ X and prime p | k, 𝒜(k/p) contains two consecutive multiples of k/p, both multiples of δ′, so δ′ | k/p. Hence X ⊆ {2δ′, …, 17δ′} and |X| ≤ 16 < h.

*Step 3 (at most one multiple of 13).* Suppose 13d and 13d′ lie in X with d < d′. 𝒜(d) and 𝒜(d′) are subsets of H with at least 13 elements each, so they share at least 26 − 17 = 9 elements. The common elements are the multiples of ℓ = lcm(d, d′) in I, so 8ℓ < M. Also |𝒜(d)| ≤ 17 gives M < 18d. Since ℓ is a multiple of d larger than d, ℓ = ud with u ≥ 2, and 8ud < 18d forces u = 2. So d′ divides 2d and d < d′, i.e. d′ = 2d. But then 𝒜(2d) has at least 13 elements, so M > 24d, contradicting M < 18d.

*Step 4 (no multiple of 13).* Suppose k₀ = 13δ ∈ X. By Step 0, δ ≥ 2. By Steps 1 to 3, Y = X ∖ {k₀} consists of 11-smooth numbers, and |Y| ≥ h. Put

 N = |𝒜(δ)| ≥ 13, E = H ∖ 𝒜(δ), ε = |E| = h − N ≤ 4.

Then 13δ ≤ M < (N + 1)δ ≤ 18δ, and M < 14δ whenever ε = 4. Elements of H that are not multiples of δ lie in E.

*Proxy principle.* Let q be a prime with P⁺(δ) ≤ q ≤ 11. Then qδ ∈ X. Indeed qδ is 11-smooth, qδ ≤ 11δ < 13δ ≤ M, qδ ≠ k₀, and P⁺(qδ) = q, so qδ/P⁺(qδ) = δ. Suppose qδ ∉ X, so qδ ∉ Y. Apply Lemma Sm⁺ to the set Y ∪ {qδ} in the window I: it gives an injection μ with y ~ μ(y) and μ(qδ) ∈ 𝒜(δ). Every element of 𝒜(δ) is adjacent to k₀. So sending k₀ to μ(qδ) and each y ∈ Y to μ(y) is an injection of X into N(X), contradicting |N(X)| < |X|.

In words: the smooth-set lemma would give the number qδ a host among the multiples of δ, and 13δ can use that host instead. So if 13δ cannot be matched, every such qδ must already be in X, and then the facets of those numbers put too many elements into H.

**Case A: 13 | δ.** Let k ∈ Y, p a prime dividing k, d = k/p. Since 13 ∤ d, a multiple td of d is a multiple of δ only if 13 | t. 𝒜(d) ⊆ H consists of consecutive multiples of d. If two of them were multiples of δ, at least 12 elements between them would lie in E; so at most one element of 𝒜(d) lies in 𝒜(δ), and

 |𝒜(d)| ≤ ε + 1.  (∗)

In particular ε ≥ 1 if Y is nonempty, and P⁺(k) ≤ |𝒜(k/P⁺(k))| ≤ ε + 1 ≤ 5 for every k ∈ Y. Count the elements of Y by largest prime factor; within each class distinct k have distinct d = k/P⁺(k).

* P⁺(k) = 2: k = 2^a with a ≥ 2. By (∗), ⌊M/2^(a−1)⌋ ≤ ε + 1, so 2^a > 2M/(ε + 2). The interval (2M/(ε+2), M] contains at most 1, 1, 2, 2 powers of 2 for ε = 1, 2, 3, 4.
* P⁺(k) = 3 (needs ε ≥ 2): d = k/3 and 𝒜(d) has at least 3 elements. Take three consecutive ones; at most one is in 𝒜(δ), so two of them are in E, at distance d or 2d. So d ∈ {Δ, Δ/2} for some difference Δ of two elements of E: at most 2·C(ε, 2) values of d, i.e. at most 2, 6, 12 elements k for ε = 2, 3, 4.
* P⁺(k) = 5 (needs ε = 4): d = k/5 and 𝒜(d) has exactly 5 elements by (∗), four of them in E. So E consists of four of five consecutive terms of a progression with difference d, and d is the smallest gap between neighbouring elements of E. At most 1 element k.

So |Y| ≤ 1, 3, 8, 15 for ε = 1, 2, 3, 4, and Y = ∅ for ε = 0. But |Y| ≥ h = N + ε ≥ 13 + ε. Contradiction.

**Case B: 13 ∤ δ.** Let p be a prime dividing δ. 𝒜(13δ/p) ⊆ H has at least p elements, and t·(13δ/p) is a multiple of δ iff p | t. So among p consecutive elements, p − 1 lie in E, and p ≤ ε + 1 ≤ 5. Hence δ = 2^a 3^b 5^c. By the proxy principle with q = 7 and q = 11: 7δ ∈ X and 11δ ∈ X.

*(i) 5 | δ.* 𝒜(7δ/5) ⊆ H has at least ⌊5M/(7δ)⌋ ≥ ⌊65/7⌋ = 9 elements, and t·(7δ/5) is a multiple of δ iff 5 | t. Among 9 consecutive values of t at most 2 are multiples of 5, so at least 7 > ε elements lie in E. Contradiction.

*(ii) 3 | δ.* Put u = δ/3. For q ∈ {7, 11, 13} let S_q be the set of elements of 𝒜(qu) that are not multiples of δ, i.e. the t·qu ∈ I with 3 ∤ t. Then S_q ⊆ E, because qu is a facet of qδ ∈ X. The number of multiples of qu in I is at least ⌊3M/(qδ)⌋ ≥ ⌊39/q⌋, i.e. at least 5, 3, 3 for q = 7, 11, 13, so |S₇| ≥ 3, |S₁₁| ≥ 2, |S₁₃| ≥ 2. Two different sets S_q, S_q′ share at most one element, because two common elements would differ by a multiple of qq′u ≥ 77δ/3 > 25δ > M.

So ε ≥ |S₇ ∪ S₁₁| ≥ 4, hence ε = 4, N = 13, M < 14δ, E = S₇ ∪ S₁₁, |S₇| = 3, |S₁₁| = 2, and S₇ ∩ S₁₁ = {c} for one point c. Since S₁₃ ⊆ E has at least 2 elements and at most one in each of S₇, S₁₁, we get S₁₃ = {a, b} with a ∈ S₇ ∖ S₁₁ and b ∈ S₁₁ ∖ S₇.

Now the distances. Since 39/7 ≤ 3M/(7δ) < 6, there are 5 or 6 multiples of 7u in I. Six consecutive values of t contain four non-multiples of 3, so there are exactly 5, say t₀, …, t₀+4, with t₀ ≡ 0 or 2 (mod 3); the non-multiples of 3 are at offsets {1, 2, 4} or {0, 2, 3}. In both cases any two elements of S₇ differ by 7u, 14u or 21u, so |a − c| ∈ {7u, 14u, 21u}. There are 3 or 4 multiples of 11u in I, with exactly 2 values of t not divisible by 3; these two values differ by 1 or 2. So |b − c| ∈ {11u, 22u}. Likewise there are 3 or 4 multiples of 13u in I with exactly 2 values of t not divisible by 3, so |a − b| ∈ {13u, 26u}.

a, b, c are three distinct points on a line, so one of the three distances is the sum of the other two. But 7j + 11l ∈ {18, 29, 25, 36, 32, 43} never equals 13 or 26; 13i + 11l ∈ {24, 35, 37, 48} never equals 7, 14 or 21; and 13i + 7j ∈ {20, 27, 34, 33, 40, 47} never equals 11 or 22. Contradiction.

*(iii) δ = 2^a, a ≥ 1.* By the proxy principle with q = 3 and q = 5: 3δ ∈ X and 5δ ∈ X. 𝒜(3δ/2) ⊆ H has at least ⌊2M/(3δ)⌋ ≥ ⌊26/3⌋ = 8 elements t·(3δ/2), and those with t odd are not multiples of δ. So at least 4 of them lie in E; hence ε = 4 and E is exactly the set of odd multiples of 3δ/2 in I: E = (3δ/2)·{w, w+2, w+4, w+6} with w odd. Next, 𝒜(5δ/2) ⊆ H has at least ⌊26/5⌋ = 5 elements, so it contains at least two odd multiples of 5δ/2, and they lie in E. Each has the form (3δ/2)(w + 2i) with 5 | w + 2i. Two different i ∈ {0, 1, 2, 3} would give 5 | 2(i − i′). Contradiction.

Cases (i) to (iii) cover every δ = 2^a 3^b 5^c ≥ 2, so Case B is impossible, and Step 4 is proved.

*Step 5.* By Steps 0 to 4 every element of X is 11-smooth. Lemma Sm gives an injection of X into I with k ~ μ(k), whose image lies in N(X). So |N(X)| ≥ |X|. Contradiction. ∎

**Why this argument stops at 18.** For n = 19 a violator may have h = 18, so ε can be 5 and the count in Case A no longer closes with these bounds; and for n ≥ 20 multiples of 17 with a non-rigid neighbourhood appear. The contradictions in (ii) and (iii) are exactly tight (the referee's minimum counts were 18 against the 17 allowed), so this argument has no slack to give away. Section 7.5 replaces the count in Case A by a different idea and goes on to n ≤ 24.

**Checks by computation.** `small_violators.py` searched every window of length 22 to 33 (3,714,480 windows) for a failure of Hall's condition among the 17-smooth composites with at most 17 neighbours, and `violator_sample.py` did the same on 120,000 windows of length up to 1,100 built around the configurations of the proof (a cofactor δ with exactly 13 to 17 multiples in the window, cofactor blocks centred on multiples of 30 and 210 or on the residues 114 to 126 modulo 2310). No failure.

**Referee.** Section 7.3 has had one independent AI referee pass (not a human), with its own code. Verdict: correct with minor repairs, all applied here: one sentence in case (ii) listed only one of the two index patterns (the conclusion was unaffected), Lemma Sm⁺ needed to be stated as part of the induction, and wording in the proxy principle. Its searches found no violator: every window for every M from 4 to 103 (306 million windows, all composites with at most 17 neighbours); every window for M from 26 to 640 given Lemma Sm (54 million windows scanned, the remaining lengths excluded by a type count); 18.7 million random and adversarial windows; 22.7 million windows on the tight cofactor patterns of cases (i) to (iii); and 41,061 runs of its own implementation of the Lemma Sm⁺ construction. Limits it reported: nothing computational covers M > 674, so Case A for large δ and Lemma Sm⁺ in general rest on the hand check alone; and two of its longer runs were cut off before finishing.

### 7.4 A second, elementary proof for n ≤ 6

Theorem S for n ≤ 6 can also be proved by hand without Lemma Sm. I keep this earlier proof because it shows what a Hall violator would have to look like.

*Proof for n ≤ 6.* Let M = max A. By Hall's theorem and Lemma M it suffices to show |N(X)| ≥ |X| for every nonempty X ⊆ A. Suppose not: |X| = j ≤ 6 and H = N(X) has h ≤ j − 1 ≤ 5 elements.

(a) *No element of X is prime.* A prime is adjacent to all M elements of I, and M ≥ n + 1 > h because A consists of n distinct integers ≥ 2.

(b) *Facets.* For k ∈ X and a prime p | k put d = k/p and let 𝒜(d) be the set of multiples of d in I. It is an arithmetic progression with difference d, it has at least ⌊M/d⌋ = ⌊pM/k⌋ ≥ p terms, and every term is adjacent to k, so 𝒜(d) ⊆ H. Hence p ≤ ⌊pM/k⌋ ≤ h ≤ 5, and every k ∈ X has the form 2^a 3^b 5^c.

Sort the elements of X by their largest prime factor.

* *Type 5* (5 | k). 𝒜(k/5) has at least 5 terms, so h = 5 and H = 𝒜(k/5). Then ⌊5M/k⌋ = 5, so k > 5M/6.
* *Type 3* (largest prime 3). 𝒜(k/3) has between 3 and 5 terms, ⌊3M/k⌋ ≤ 5 gives k > M/2, so d = k/3 lies in (M/6, M/3].
* *Type 2* (k = 2^a, a ≥ 2). 𝒜(k/2) has at least 2 terms, and ⌊2M/k⌋ ≤ 5 gives k > M/3. At most two powers of 2 lie in (M/3, M].

Distinct elements of the same type 5 or 3 have distinct k/5, respectively k/3. Let e₅, e₃, e₂ be the numbers of elements of each type, so j = e₅ + e₃ + e₂ and e₂ ≤ 2.

(c) *e₅ ≤ 1.* A finite arithmetic progression with at least two terms has only one common difference, and H = 𝒜(k/5) for every type-5 element k.

(d) *Two type-3 progressions.* Let d < d′ be k/3 for two type-3 elements of X (so both progressions lie in the same set H with h ≤ 5). Then 𝒜(d) and 𝒜(d′) have at most one common term, unless d′ = 3d/2 and H = {u, u+d, u+3d/2, u+2d, u+3d} for some u. Indeed, if u < v are common terms then v − u = sd = s′d′ with 1 ≤ s′ < s ≤ 4 (s ≤ 4 because u, u+d, …, u+sd all lie in 𝒜(d) ⊆ H and h ≤ 5), and d′/d = s/s′ lies in (1, 2) because both lie in (M/6, M/3]. So (s, s′) is (3, 2) or (4, 3). If (4, 3), then 𝒜(d) has at least 5 terms, hence exactly 5, so H = 𝒜(d) and all differences in H are multiples of d; but u + d′ lies between u and v, so it is in I and in 𝒜(d′) ⊆ H, and d′ = 4d/3 is not a multiple of d. If (3, 2), then u, u+d, u+2d, u+3d and u + 3d/2 are five distinct elements of H, so H is that set.

(e) *e₃ ≤ 2, and e₃ = 2 forces h = 5.* Suppose there are three type-3 elements. If two of the progressions share two terms, let d and 3d/2 be their differences; H is the five-element set of (d). The remaining progression has three consecutive terms in H, and the three-term progressions inside u + {0, d, 3d/2, 2d, 3d} have difference d, 3d/2 or d/2. Its difference d″ is distinct from d and 3d/2 (distinct type-3 elements have distinct k/3), so d″ = d/2 ≤ M/6, which is not in (M/6, M/3]. If no two share two terms, the first progression gives at least 3 elements of H, the second at least 3 − 1 new ones and the third at least 3 − 1 − 1, in total at least 6 > h. So e₃ ≤ 2. If e₃ = 2, then either the two progressions share at most one term and h ≥ 3 + 3 − 1 = 5, or they share two and h = 5 by (d).

(f) *If e₅ = 1 then e₃ ≤ 1.* Here H = {u, u+δ, …, u+4δ} with δ = k/5 > M/6. A type-3 progression has three consecutive terms in H, so its difference d is δ or 2δ. But 2δ > M/3 ≥ d, so d = δ, which determines the element.

Now count. If e₅ = 1, then h = 5 and j ≤ 1 + 1 + 2 = 4. If e₅ = 0 and e₃ = 2, then h = 5 and j ≤ 4. If e₅ = 0 and e₃ = 1, then j ≤ 3, so h ≤ 2, but the type-3 element has at least 3 neighbours. If e₅ = e₃ = 0, then j ≤ 2, so h ≤ 1, but a power of 2 has at least 2 neighbours. Each case contradicts h ≤ j − 1. ∎

**Check by computation** (`small_violators.py`). By (b), a failure with j ≤ 7 involves only numbers 2^a 3^b 5^c, and their neighbourhoods depend only on x modulo 2^α 3^β 5^γ, where these are the largest powers not exceeding M/2 (every facet k/p is at most M/2). For every M from 4 to 130 and every such x (1,653,040 windows) there is no failure of Hall's condition among the 5-smooth composites with at most 6 neighbours. This agrees with Theorem S.

**Referee for 7.4.** One independent AI referee pass: correct with minor repairs (one unstated reason and some wording), applied above. It checked 1,653,040 windows exhaustively with its own code and about 120 million windows in total.

**What is left.** Section 7.5 reaches n ≤ 24 and explains why it stops there. Beyond that, the cleanest way forward would be to prove the smooth-set lemma for 13 unconditionally (the induction fails in a single known configuration, isolated in Lemma Sm′, and the statement itself survived every test), and then to repeat the analysis of 7.5 with the primes from 17 on. For general n the statement to prove is: j composite numbers cannot have all multiples of all their facets inside j − 1 window elements, at least when the numbers fill at most half the window. The numbers involved are (j − 1)-smooth, so the question is how far the smooth-set lemma extends when the size of the set is also bounded.

### 7.5 Extension to n ≤ 24

*Status: two independent AI referee passes (not human), each with its own code; verdicts and limits are at the end of this subsection. Sections 7.1 to 7.4 do not depend on this subsection.*

**Theorem S″.** For every set A of n ≤ 24 integers ≥ 2 and every x ≥ 0, Γ(A, I) has a matching saturating A. Hence g(n) ≤ 2n for every n ≤ 24.

The argument does not use Section 7.3; it uses Lemma Sm, a version of it for 13-smooth sets that holds unless one explicit configuration occurs (Lemma Sm′), and the fact that two different progressions of at least 13 window elements cannot both fit into 23 elements (Lemma P). Recall that a *facet* of k is k/p for a prime p | k, and that for composite k, k ~ b if and only if some facet of k divides b.

#### Notation for the six primes

p₁, …, p₆ = 2, 3, 5, 7, 11, 13. For 0 ≤ i ≤ 6 put Q_i = p₁ ⋯ p_i and R_i = {p_{i+1}, …, p₆}. s_i(L) is the number of integers in [2, L] all of whose prime factors lie in R_i, and m_i(L) is the least number of integers coprime to Q_i among L consecutive integers.

**Counting fact C′.** s_i(L) ≤ m_i(L) for 0 ≤ i ≤ 5 and all L ≥ 1, except for (i, L) = (3, 13), (4, 13), (5, 13). There s_i(13) = 3, 2, 1 and m_i(13) = 2, 1, 0.

*Proof.* As for fact C in Section 7.1: m_i is non-decreasing and periodic-additive, s_i is constant between consecutive R_i-smooth numbers, so it suffices to check smooth L, and after a failing L to check the following integers one by one until the inequality holds again. For L ≤ 2⁴⁰ this is a finite computation (`ext23_checks.py`, part 1: 116,856, 14,132, 2,244, 421, 74 and 10 smooth values at levels 0 to 5; the only failures are the three listed, and at L = 14 the inequality holds again at each of those levels). For L ≥ 2⁴⁰ with t = ⌊log₂ L⌋ ≥ 40: s_i(L) ≤ (1 + t)⁶ ≤ 2^t/5 ≤ L/5, since 41⁶ < 2⁴⁰/5 and ((t+2)/(t+1))⁶ < 2; and m_i(L) ≥ φ(Q_i)(L/Q_i − 1) ≥ (16/77)L − 480 ≥ L/5 because L ≥ 61,600. ∎

#### Lemma Sm′ (13-smooth sets, conditional)

Let X be a finite set of 13-smooth integers ≥ 2 and W a set of consecutive positive integers with |W| ≥ max X. Call an integer c ≥ 2 *critical* if 13c ∈ X, exactly 13 elements of W are multiples of c, and r = P⁺(c) is 7, 11 or 13. Suppose that for every critical c

 #{q prime : r ≤ q ≤ 13, qc ∈ X} ≤ #{j : cj ∈ W, j has no prime factor below r}.  (†)

Then there is an injection μ : X → W with k ~ μ(k) and (k/P⁺(k)) | μ(k) for every k ∈ X.

In particular the conclusion holds whenever there is no critical c.

*Proof.* For 0 ≤ i ≤ 6 let S_i′ be the statement: for every finite set X of integers ≥ 2 with all prime factors in R_i and every set W of consecutive positive integers with |W| ≥ max X that satisfy (H_i) below, there is an injection μ : X → W with k ~ μ(k), gcd(μ(k), Q_i) = 1 and (k/P⁺(k)) | μ(k).

(H_i): for every integer c ≥ 1 such that 13c ∈ X and exactly 13 elements of W are multiples of c, define ℓ = i if c = 1, and otherwise by p_{ℓ+1} = P⁺(c) (c divides an element of X, so its prime factors lie in R_i and i ≤ ℓ ≤ 5). Then

 #{q prime : p_{ℓ+1} ≤ q ≤ 13, qc ∈ X} ≤ #{j : cj ∈ W, gcd(j, Q_ℓ) = 1}.

When ℓ ≤ 2 this inequality is automatic: the left side is at most the number of primes in [p_{ℓ+1}, 13], which is 6, 5, 4 for ℓ = 0, 1, 2, and the right side counts integers coprime to Q_ℓ among 13 consecutive integers j, which is at least m_ℓ(13) = 13, 6, 4. So for i = 0, (H₀) is equivalent to requiring (†) for every critical c (the cases c = 1 and P⁺(c) ≤ 5 are automatic), and S₀′ is the lemma. S₆′ is trivial (X = ∅).

We prove S_i′ from S_{i+1}′ by strong induction on max X (all windows at once). Let p = p_{i+1} and partition X into X₁ = {k : p | k, k ≠ p}, X₂ = {k : p ∤ k, k composite}, X₃ = the primes in X.

*X₁.* X₁/p has prime factors in R_i and smaller maximum; W/p = {j : pj ∈ W} is a set of consecutive positive integers with at least ⌊|W|/p⌋ ≥ max(X₁/p) elements. (H_i) holds for (X₁/p, W/p): if c′ ≥ 1, 13c′ ∈ X₁/p and exactly 13 elements of W/p are multiples of c′, put c = pc′. Then 13c ∈ X, exactly 13 elements of W are multiples of c, and the index ℓ is the same for c′ (in the instance X₁/p, W/p) and for c (in X, W): if c′ = 1 both are i, and if c′ ≥ 2 all prime factors of c′ are ≥ p so P⁺(pc′) = P⁺(c′). The left side for c′ is at most the left side for c (as X₁ ⊆ X), and the right sides are equal (j ↦ j). So the induction hypothesis gives ν on X₁/p; put μ(k) = p·ν(k/p). Then k ~ μ(k), μ(k) is coprime to Q_i and divisible by p, and since P⁺(k/p) = P⁺(k), μ(k) is a multiple of k/P⁺(k).

*X₂.* Its elements have prime factors in R_{i+1}. (H_{i+1}) holds for (X₂, W): the case c = 1 does not occur because 13 ∉ X₂; for c ≥ 2 with 13c ∈ X₂ the index ℓ is the same as for (X, W), the left side only decreases and the right side is the same. S_{i+1}′ gives an injection of X₂ into elements of W coprime to Q_i p; these are not divisible by p, so they differ from the values used for X₁.

*X₃.* Primes are adjacent to everything and k/P⁺(k) = 1, so it suffices that |X| ≤ #{b ∈ W : gcd(b, Q_i) = 1}.
If |W| ≠ 13 or i ≤ 2: |X| ≤ s_i(max X) ≤ s_i(|W|) ≤ m_i(|W|) ≤ #{b ∈ W : gcd(b, Q_i) = 1}, the middle inequality by C′.
If |W| = 13 and i ∈ {3, 4, 5}: all elements of X are ≤ 13 with prime factors ≥ 7, so X ⊆ {7, 11, 13} consists of primes ≥ p_{i+1}. If 13 ∉ X then |X| ≤ s_i(13) − 1 = m_i(13). If 13 ∈ X, apply (H_i) with c = 1 (so ℓ = i): |X| ≤ #{j ∈ W : gcd(j, Q_i) = 1}. ∎

**Check.** `ext23_checks.py`, part 5, runs this construction on random 13-smooth sets and windows (including windows built to make some c critical) and verifies the output exactly; see the log for counts.

#### Lemma P (two long progressions)

If d ≠ d′ and both 𝒜(d) and 𝒜(d′) have at least 13 elements, then |𝒜(d) ∪ 𝒜(d′)| ≥ 24.

*Proof.* Let d < d′, N = |𝒜(d)|, and lcm(d, d′) = ud = vd′ with u > v ≥ 1. The common elements are the multiples of ud, i.e. every u-th element of 𝒜(d), so there are at most ⌈N/u⌉ of them, and the union has at least 13 + f(N) elements, where f(N) = N − ⌈N/u⌉ is non-decreasing in N. Thirteen multiples of d′ lie in I, so 12d′ < M, hence M/d > 12u/v and N ≥ ⌊M/d⌋ ≥ ⌊12u/v⌋; also N ≥ 13.

* u = 2: v = 1, N ≥ 24, f(N) ≥ 12.
* u = 3: v ≤ 2, N ≥ 18, f(N) ≥ 12.
* u = 4: v ≤ 3, N ≥ 16, f(N) ≥ 12.
* u = 5: v ≤ 4, N ≥ 15, f(N) ≥ 12.
* u = 6: v ≤ 5, N ≥ 14, f(N) ≥ 11.
* u ≥ 7: N ≥ 13, f(N) ≥ 13 − ⌈13/7⌉ = 11.

So the union has at least 24 elements. ∎

(Brute force over all d < d′ ≤ 34, all M and x: the minimum is 25; `ext23_checks.py`, part 3.)

#### Two counts of odd numbers

(O1) Among 17 consecutive odd integers at least 7 are divisible by 3 or 5.
(O2) Among 19 consecutive odd integers at least 5 are divisible by 5 or 7.

*Proof.* Number the integers 0, 1, 2, …. The multiples of an odd integer m occupy one residue class of indices modulo m.
(O1) Indices 0..16. A class mod 3 has ≥ 5 indices, a class mod 5 has ≥ 3, a class mod 15 has ≤ 2. If the class mod 15 has ≤ 1 index the count is ≥ 5 + 3 − 1 = 7. If it has 2 (indices i, i + 15) then the class mod 3 has 6 indices and the class mod 5 has 4, and the count is 6 + 4 − 2 = 8.
(O2) Indices 0..18. A class mod 5 has ≥ 3 indices, with exactly 3 only for {4, 9, 14}; a class mod 7 has ≥ 2, with exactly 2 only for {5, 12} or {6, 13}; a class mod 35 has ≤ 1. If one of the two classes is larger than its minimum the count is ≥ 4 + 2 − 1 = 5 or 3 + 3 − 1 = 5. Otherwise the two classes are disjoint and the count is 3 + 2 = 5. ∎

#### Theorem S″

For every set A of n ≤ 24 integers ≥ 2 and every x ≥ 0, Γ(A, I) has a matching saturating A. Hence g(n) ≤ 2n for every n ≤ 24.

*Proof.* Suppose not. By Hall's theorem there is X ⊆ A with H = N(X) and h = |H| < |X| ≤ 24, so h ≤ 23. What the argument below shows is: for every window I of length M and every X ⊆ {2, …, M}, |N(X)| ≤ 23 implies |X| ≤ |N(X)|. Besides h ≤ 23 and |X| ≥ h + 1 it uses only X ⊆ {2, …, M} and |I| = M.

*Notation in this proof.* From Step 2 on, L is the set 𝒜(δ) (not a length), S and S′ are sets of primes, and S₅, S₇ in Step 5 are sets of window elements; none of these is one of the statements S_i of Section 7.1. The letter r is a prime whose meaning is fixed at the start of each step.

**Step 0 (no primes).** A prime in X is adjacent to all of I, so h = M; but X ⊆ {2, …, M} gives |X| ≤ M − 1 < h.

**Step 1 (facets).** For k ∈ X and a prime p | k, 𝒜(k/p) ⊆ H and it has at least p elements. So p ≤ 23.

**Step 2 (primes ≥ 13).** Call a prime *big* if it is ≥ 13. By Lemma P and h ≤ 23 there is at most one integer d with 𝒜(d) ⊆ H and |𝒜(d)| ≥ 13. If no element of X has a big prime factor, X is 11-smooth and Lemma Sm (with W = I) gives an injection of X into N(X), contradicting |N(X)| < |X|. Otherwise some k ∈ X has a big prime factor p, and by Step 1 𝒜(k/p) ⊆ H has at least p ≥ 13 elements. So such an integer exists; it is unique, and we call it δ. For every k ∈ X and every big prime p | k, 𝒜(k/p) ⊆ H has at least p ≥ 13 elements, so k/p = δ. Consequently:

(a) every k ∈ X has at most one big prime among its prime factors, and if it has one, p, then k = pδ;
(b) with S = {p big prime : pδ ∈ X}, which is not empty, the elements of X having a big prime factor are exactly the pδ, p ∈ S; all other elements of X are 11-smooth;
(c) if a big prime r divides δ, then S = {r} (for p ∈ S, both p and r divide pδ, so p = r by (a)), and δ = D·r^e with e ≥ 1 and D 11-smooth.

Put L = 𝒜(δ), N = |L|, E = H ∖ L, ε = |E| = h − N, and J = {j : δj ∈ I}, a set of N consecutive integers. Let q* = max S. Then N ≥ q* ≥ 13 and q*δ ≤ M < (N + 1)δ. Elements of H that are not multiples of δ lie in E.

**Step 3 (rigidity: N ≤ h − 1).** Suppose N = h, so H = L. For k ∈ X and a prime p | k, 𝒜(k/p) contains two consecutive multiples of k/p, both multiples of δ, so δ | k/p. Hence k = δm with 2 ≤ m ≤ M/δ < N + 1, so X ⊆ {2δ, …, Nδ} and |X| ≤ N − 1 < h. Contradiction. So N ≤ h − 1 ≤ 22; in particular 23 ∉ S, i.e. S ⊆ {13, 17, 19}, M < 23δ, and ε ≥ 1.

**Step 4 (Case A: a big prime r divides δ).** By (c), S = {r}, k₀ = rδ is the only element of X with a big prime factor, δ = D r^e, and Y = X ∖ {k₀} is 11-smooth with |Y| ≥ h. Here ε ≤ 23 − 13 = 10.

Let y ∈ Y, p a prime dividing y, d = y/p. Since r ∤ d, an element td of 𝒜(d) lies in L only if r | t. If 𝒜(d) contained two elements of L, take two with no element of L between them: their values of t differ by a multiple of r, so at least r − 1 ≥ 12 elements of 𝒜(d) lie strictly between them, and these lie in H ∖ L = E, while ε ≤ 10. So |𝒜(d) ∩ L| ≤ 1 and |𝒜(d)| ≤ ε + 1 ≤ 11. Hence ⌊M/d⌋ ≤ 11 and d > M/12.

J has at least 13 elements, and any 10 consecutive integers contain one coprime to 210; fix j₀ ∈ J coprime to 210 and f₀ = δj₀ ∈ L.

*Claim.* If y ∈ Y is adjacent to f₀ then 11 | y, ε = 10 and 𝒜(y/11) ⊇ E.
Indeed some facet d of y divides f₀ = D r^e j₀, and r ∤ d, so d | D j₀. Put t = d / gcd(d, D); then t | j₀. All prime factors of t are ≤ 11 and j₀ is coprime to 210, so t is a power of 11. If t = 1 then d | D, so d ≤ D = δ/r^e ≤ δ/13 ≤ M/169, contradicting d > M/12. So 11 | d | y. Then |𝒜(y/11)| ≥ 11, so |𝒜(y/11)| = 11 = ε + 1, ε = 10, and the ten elements of 𝒜(y/11) outside L are all of E.

*If ε ≤ 9.* No element of Y is adjacent to f₀, so N(Y) ⊆ H ∖ {f₀}. Lemma Sm gives an injection of Y into N(Y), so |Y| ≤ h − 1, contradicting |Y| ≥ h.

*If ε = 10* (so N = 13 and h = 23). Let Y₁₁ be the set of y ∈ Y adjacent to f₀. For y ∈ Y₁₁, E consists of ten of the eleven terms of the progression 𝒜(y/11); ten of eleven consecutive terms always include two neighbouring terms, so y/11 is the smallest gap between two elements of E. Hence |Y₁₁| ≤ 1. Lemma Sm applied to Y ∖ Y₁₁ gives |Y ∖ Y₁₁| ≤ h − 1, because N(Y ∖ Y₁₁) ⊆ H ∖ {f₀}. If Y₁₁ = ∅ this contradicts |Y| ≥ h. So Y₁₁ = {y₁}; put d₁ = y₁/11. Then E ⊂ d₁ℤ, |𝒜(d₁)| = 11, so M < 12d₁, and 11d₁ ≤ M. Now count Y. For y ∈ Y let p = P⁺(y) and d = y/p; recall |𝒜(d)| ≤ 11, |𝒜(d) ∩ L| ≤ 1 and d > M/12.

* p = 2: y is a power of 2 with y = 2d > M/6. At most 3 powers of 2 lie in (M/6, M].
* p ≥ 3: 𝒜(d) has at least 3 elements; among three consecutive ones at most one is in L, so two are in E ⊂ d₁ℤ, at distance d or 2d. Hence 2d = a d₁ with an integer a. From d ≤ M/3 < 4d₁ we get a ≤ 7, and from d > M/12 ≥ 11d₁/12 we get a ≥ 2.
 – a odd, a ∈ {3, 5, 7}: an element t·d = t a d₁/2 lies in d₁ℤ only for even t; for odd t it is not in E, hence in L. So at most one t is odd, |𝒜(d)| ≤ 3, p = 3 and y = 3d: at most 3 elements.
 – a even, d = b d₁ with b ∈ {1, 2, 3}: y = p b d₁ ≤ M < 12 d₁ gives pb ≤ 11. For b = 1: p ∈ {3, 5, 7, 11}; b = 2: p ∈ {3, 5}; b = 3: p = 3. At most 7 elements.

So |Y| ≤ 3 + 3 + 7 = 13 < 23 ≤ |Y|. Contradiction.

**From now on δ is 11-smooth (Case B).**

**Step 5 (17 or 19 in S).** Suppose S′ = S ∩ {17, 19} ≠ ∅. Then q* = max S = max S′, so N ≥ q* and ε ≤ 23 − q*: ε ≤ 6 if q* = 17 and ε ≤ 4 if q* = 19.

*(5a) Primes of δ.* Let p | δ. 𝒜(q*δ/p) ⊆ H has at least ⌊pM/(q*δ)⌋ ≥ p elements t·(q*δ/p), and such an element lies in L iff p | t (here p ≤ 11 < q*, because δ is 11-smooth). So p − 1 of any p consecutive ones lie in E, and p ≤ ε + 1.

*(5b) Proxies.* Recall δ ≥ 2 (Step 0), so P⁺(δ) is defined. Let Π′ be the set of primes p̃ with P⁺(δ) ≤ p̃ ≤ 13 and T′ = {p̃ ∈ Π′ : p̃δ ∈ X}. Then |Π′ ∖ T′| ≤ |S′| − 1.
Suppose not, and choose P* ⊆ Π′ ∖ T′ with |P*| = |S′|. Let X* = (X ∖ {qδ : q ∈ S′}) ∪ {p̃δ : p̃ ∈ P*}. By (b) and S ⊆ {13, 17, 19} (Step 3), X* is 13-smooth; its elements are ≤ M; the p̃δ are new, distinct elements. There is no critical c for (X*, I): if 13c ∈ X* then either 13c ∈ X, so c = δ by Step 2, or 13c = p̃δ with δ 11-smooth, so p̃ = 13 and again c = δ; and δ has N ≥ 17 multiples in I, not 13. So Lemma Sm′ applies and gives an injection μ of X* into I with k ~ μ(k) and (k/P⁺(k)) | μ(k). For p̃ ∈ P*, P⁺(p̃δ) = p̃, so μ(p̃δ) is a multiple of δ, i.e. μ(p̃δ) ∈ L, and every element of L is adjacent to every qδ. Replacing the |S′| proxies by the |S′| elements qδ, q ∈ S′, on the same hosts gives an injection of X into N(X). Contradiction.

*(5c) Facets of the p̃δ.* Let p̃ ∈ T′ and let p ≠ p̃ be a prime dividing δ. Then 𝒜(p̃δ/p) ⊆ H has at least ν = ⌊pq*/p̃⌋ elements t·(p̃δ/p) with consecutive t, and such an element lies in L iff p | t. So at least e(p, p̃) = ν − ⌈ν/p⌉ of them lie in E, and e(p, p̃) ≤ ε.

*q* = 17.* Then S′ = {17}, so T′ = Π′ by (5b), and ε ≤ 6, so the primes of δ are ≤ 7 by (5a).
 – If 7 | δ: 11 ∈ Π′ = T′ but e(7, 11) = 10 − 2 = 8 > 6.
 – Else if 5 | δ: 7 ∈ T′ but e(5, 7) = 12 − 3 = 9 > 6.
 – Else if 3 | δ: 5, 7 ∈ T′. e(3, 5) = 10 − 4 = 6, so ε = 6 and E is exactly the set S₅ of elements of 𝒜(5δ/3) outside L. The set S₇ of elements of 𝒜(7δ/3) outside L has at least e(3, 7) = 7 − 3 = 4 elements, all in E = S₅, so all multiples of 35δ/3. Four multiples of 35δ/3 span 35δ > M.
 – Else δ = 2^a with a ≥ 1: 3, 5 ∈ T′. I contains t·δ/2 for at least 34 consecutive t, hence for 17 consecutive odd t. For odd t the element is not in L; if 3 | t it lies in 𝒜(3δ/2) ⊆ H and if 5 | t in 𝒜(5δ/2) ⊆ H, so in E. By (O1), ε ≥ 7 > 6.

*q* = 19.* Then ε ≤ 4 and the primes of δ are ≤ 5.
 – If 5 | δ: Π′ = {5, 7, 11, 13} and e(5, 7) = 13 − 3 = 10, e(5, 11) = 8 − 2 = 6, e(5, 13) = 7 − 2 = 5, all > 4. So |Π′ ∖ T′| ≥ 3 > |S′| − 1.
 – Else if 3 | δ: 5, 7 ∈ Π′ and e(3, 5) = 11 − 4 = 7, e(3, 7) = 8 − 3 = 5, both > 4. So |Π′ ∖ T′| ≥ 2 > |S′| − 1.
 – Else δ = 2^a: e(2, 3) = 12 − 6 = 6 > 4, so 3 ∉ T′. By (5b), |S′| = 2 and T′ = Π′ ∖ {3} ∋ 5, 7. I contains t·δ/2 for at least 38 consecutive t, hence for 19 consecutive odd t, and as before those with 5 | t or 7 | t lie in E. By (O2), ε ≥ 5 > 4.

Each case is a contradiction, so S′ = ∅.

**Step 6 (S = {13}).** Now k₀ = 13δ is the only element of X with a big prime factor, so X is 13-smooth and 13δ is its only multiple of 13. Apply Lemma Sm′ to X and W = I. If (†) holds for every critical c, we get an injection of X into N(X), a contradiction. So some critical c violates (†). Since 13c ∈ X, c = δ. So N = 13, M < 14δ, and r = P⁺(δ) ∈ {7, 11} (r = 13 is excluded because δ is 11-smooth in Case B).

*r = 7.* The right side of (†) is at least m₃(13) = 2, so the left side is 3: 7δ, 11δ, 13δ ∈ X. 𝒜(11δ/7) ⊆ H has at least ⌊7M/(11δ)⌋ ≥ 8 elements t·(11δ/7), in L iff 7 | t (7 divides neither 11 nor 13); so at least 6 lie in E. 𝒜(13δ/7) ⊆ H has at least 7 elements, at least 6 in E. A common element is a multiple of 143δ/7 > 20δ > M, so there is at most one. Hence ε ≥ 11 and h ≥ 24. Contradiction.

*r = 11.* The right side of (†) is at least m₄(13) = 1, so 11δ, 13δ ∈ X. 𝒜(13δ/11) ⊆ H has at least ⌊11M/(13δ)⌋ ≥ 11 elements t·(13δ/11), in L iff 11 | t; so at least 10 lie in E, ε ≥ 10 and h ≥ 23. So h = 23, ε = 10, and E is exactly the set of elements of 𝒜(13δ/11) outside L.

Put u = δ/11. Then L consists of multiples of 11u and E of multiples of 13u, so H ⊂ uℤ and b/u is divisible by 11 or 13 for every b ∈ H. For k ∈ X and a prime p | k, 𝒜(k/p) contains two consecutive multiples of k/p, both in uℤ, so u | k/p. Write k = um; then 2 ≤ m ≤ M/u < 154. For a prime p | m put d′ = m/p; the elements of 𝒜(k/p) are t d′ u for at least p consecutive values of t, and each t d′ is divisible by 11 or 13.

(∗) If gcd(d′, 143) = 1 then each such t is divisible by 11 or 13. Among three consecutive integers at most one is divisible by 11 and at most one by 13. So there are at most two values of t, hence p = 2 and |𝒜(k/2)| = 2.

 – If 11 | m: take p = 11. There are at least 11 values of t, so by (∗) d′ = m/11 is divisible by 11 or 13, i.e. 121 | m or 143 | m; as m < 154, m ∈ {121, 143}.
 – If 13 | m and 11 ∤ m: take p = 13. By (∗), 13 | m/13, so 169 | m, impossible.
 – If gcd(m, 143) = 1: by (∗) every prime factor of m is 2, so m = 2^a, and |𝒜(2^(a−1) u)| = 2 gives ⌊M/(2^(a−1) u)⌋ ≤ 2, so 2^(a−1) > M/(3u) ≥ 143/3, 2^(a−1) ≥ 64 and m ≥ 128; as m < 154, m = 128.

So X ⊆ {121u, 128u, 143u} and |X| ≤ 3 < 24. Contradiction.

All cases lead to a contradiction, which proves the theorem. ∎

#### Why it stops at 24

For n = 25 a violator may have h = 24, and then Lemma P no longer gives a unique long progression from the bound 24 alone, a multiple of 23 need not be rigid, and the tight configurations of Steps 4 and 6 multiply. In the language of Section 7.2, n ≤ 24 is exactly the range one would get if 13, 17 and 19 were all "good"; this proof reaches it without deciding that.

**Checks by computation** (`ext23_checks.py`, `small_violators.py`, `violator_sample.py`). Fact C′ for every smooth L ≤ 2⁴⁰; Lemma P by brute force for d < d′ ≤ 34 (minimum union 25); the values e(p, p̃) and the counts (O1), (O2) over all windows; the construction of Lemma Sm′ on 1,200 random instances, where it succeeded and was verified exactly in all 1,076 cases in which (†) held and failed in the other 124. Searches for a failure of Hall's condition among all 23-smooth composites with at most 23 neighbours: every window for M from 22 to 33 (3,714,480 windows) and 328,503 windows of length up to 1,100 built around the configurations of the proof. No failure.

**Further searches after the first referee pass** (`tight_windows.py`, `largeM/`). These are the large-window searches that referee had left undone. They use its engine (`referee6/vec.py`: a vectorised greedy matching of all k with at most 23 neighbours; where greedy fails, an exact maximum matching and an exact search for a small violator), whose self-tests were re-run on this machine.

* *Random and adversarial windows* (the referee's own `vec_search.py`, unchanged): 180,839,329 windows for every M from 54 to 400, 92,731,758 for every M from 401 to 1,200, and 16,063,563 for every third M from 1,201 to 3,000.
* *Windows built around the places where the proof has no slack.* For the smallest scales the window position runs over every residue of a structural period (which fixes the multiples of δ, of the secondary facets, and the pattern of small primes among the cofactors), each with several random lifts; larger scales are sampled. Step 6 with r = 7 (δ = 7u, 91 ≤ M ≤ 1,959): 67,872,318 windows, of which 2,262,346 have a cofactor block with only two integers coprime to 30. Step 6 with r = 11 (143 ≤ M ≤ 1,847): 37,054,850 windows, 352,460 of them with only one cofactor coprime to 210. Step 4 with δ = 13D (169 ≤ M ≤ 2,365): 41,885,672 windows, 21,798,453 of them containing an 11-term progression that meets the multiples of δ exactly once. Step 4 with r = 17 or 19: 29,841,832 windows. Step 5 (δ = 2, 3, 4, 6, 8, 9, 12 and larger, with 17 to 22 multiples in the window, 34 ≤ M ≤ 1,103): 159,288,152 windows.
* *Exhaustive* (the referee's `exhaustive2.py`, unchanged): every window for M = 55 to 75, 92 to 94, 100 and 101 (43,167,524,400 windows; together with the first referee's runs this covers every M ≤ 75).

No violator in any of these. In all 335,942,824 windows of the second group the whole set of k with at most 23 neighbours could be matched at once; on a subsample of 12,278 of them the author's independent matching code (`violator_sample.py`) agreed, and the exact minimum of |N(X)| − |X| over the sets X with |N(X)| ≤ 23 was at least 1 every time.

**Referees.** Section 7.5 has had two independent AI referee passes (not human), each with its own code and neither with access to the other's work or verdict.

*Second pass* (`referee7/`, report in `referee7/REPORT.md`; it was given the text above before these repairs, without any verdict or evidence). Verdict: fact C′, Lemma Sm′, Lemma P, (O1), (O2) and Steps 0, 1, 3, 4 and 6 correct; Steps 2 and 5 correct with minor repairs; "no error and no gap; the only problems are wording-level". It lists nine wording items (an existence statement in Step 2, a prime silently assumed different from q* in Step 5, a symbol defined twice, an incomplete chain in Lemma Sm′, notation clashes, and similar), all applied above. It reports re-deriving every sentence by hand, including the proofs of Lemma M, Sm and Sm⁺. Its computations: fact C′ recomputed for smooth L ≤ 2⁴⁰ (the same counts at every level) and every L ≤ 20,000; its own implementation of the Lemma Sm′ construction, successful and verified exactly on all 1,087,885 sets where (†) held and failing on all 189,213 where it did not (an injection with the required property nevertheless existed in every one of those); Lemma P over 267,876,522 cases (minimum union 25); the intermediate claims of Steps 3 to 6 that use only h ≤ 23, on several million windows, where the bounds 24, 24 and 23 of Steps 5 and 6 are attained exactly; and a direct search for a violator in 544,372,139 windows, including every window for every M ≤ 39 with its own engine. Limits it reported: exhaustive only for M ≤ 39; fact C′ beyond 2⁴⁰ rests on the hand-checked tail bound; its engineered windows cover the stated residue classes and other moduli only through random lifts.

*First pass* (`referee6/`). Verdict: fact C′, Lemma Sm′ and Lemma P correct; (O1), (O2) and Theorem S″ correct with minor repairs, all of them wording and all applied here (seven items; no gap found). It reports reading every step by hand. Its computations: fact C′ recomputed for smooth L ≤ 2⁶⁴ and every L ≤ 10⁶; its own implementation of Lemma Sm′ on 99,437 instances (successful and verified in all 76,152 where (†) held, failing in all 23,285 where it did not); Lemma P over 104,873,890 cases (minimum 25); and a direct search for a violator among all k ≤ M with at most 23 neighbours in every window for every M from 2 to 53 (2,105,346,882 windows, none found). Limits it reported: its run was interrupted once, so nothing exhaustive covers M ≥ 55 and its random and adversarial searches for larger M were not run at scale; the tight configurations of Steps 4 and 6 need M ≥ 91, 143 or 169 and were checked only structurally (the possible elements were enumerated and lie inside the proof's lists), not by a matching search. (Its log also contains M = 54: 183,783,600 windows, none.) The further searches above were run to close these gaps.

*Where this leaves 7.5.* Two independent readings of the proof found no gap. By computer the theorem is checked in every window for every M ≤ 75 and for the further lengths listed above; beyond that it is checked on samples only, and it rests on the hand proof.

## 8. What is not done

* The full conjecture is not proved. Neither (H_2) nor the matching statement of Section 6 is established in general. I tried several routes (induction on atoms, level-set comparisons, charging to aligned multiples, a fractional two-part assignment with a second-moment loss bound, laminar families by smallest prime factor, induction on M through tight sets). None closes. The induction step is false in isolation because of Hensley–Richards windows, and the fractional assignment loses a constant fraction when A is dense along a divisor chain. A further attempt on 10 November 2026, aimed at (H_2) for 0/1 weights, is recorded in Section 9: it gives the thin case (Theorem A), an induction that fails by a small margin for some sets of primes (9.4), a stronger induction that settles more sets (Theorem C, 9.6), and finally a proof of (H_2) for every 0/1 weight (Theorem E, 9.7). For weights strictly between 0 and 1, which the reduction of Sections 2 and 3 needs, the inequality is not proved; Section 9.9 reduces it, with multiplicity, to Statement (M), which is not proved either (only its cases p ≤ 17).
* The stronger question g(n) ≤ 2n is proved only for n ≤ 24 (Section 7). The proof is new in this note. Each of its four parts (7.1 and 7.2 for n ≤ 14, 7.3 for n ≤ 18, 7.4, and 7.5 for n ≤ 24) has had at least one independent AI referee pass with the verdict "correct" or "correct with minor repairs", and the repairs are applied; 7.5 has had two, the second by a referee that saw neither the first verdict nor any code. No human mathematician has read it and it is not formalised. By computer, Theorem S″ is checked in every window only for M ≤ 75 and a few further lengths; for larger M the searches are samples (about 650 million windows with M up to 3,000, almost all of them run by the author with the first referee's engine). Corollary Sm in 7.1 was added after the referee passes.
* Section 9 is new. Theorem R′, Lemmas 9.1 to 9.5 and Theorem A have had one independent AI referee pass (correct; the referee found four overstatements in the surrounding commentary, now corrected). Section 9.4 (Lemma 9.6 and the induction that does not close) and Section 9.5 (Theorem B and the conjecture that would finish the 0/1 case) are checked by computation only; Theorem B itself is a three-line consequence of the refereed lemmas. Section 9.6 (Theorem C) and Section 9.7 (Theorems D and E: threshold 2 for every 0/1 weight) have each had one independent AI referee pass with its own code (referees 9 and 10); both found no error. Theorem E is new as far as I know (Chen's repository lists threshold 4 for 0/1 weights), but Theorems A, R′ and E may be known or easy consequences of known work; I only read the README of Chen's repository and did not search the literature. No human mathematician has read any of Section 9.
* Section 9.9 is new (11 November 2026). Theorem G (Statement (M) implies (H_2) for every weight, with multiplicity) has a complete written proof, was re-derived and checked numerically by a second AI session with its own program, and has had one independent AI referee pass (referee 12: no error; wording repairs applied), as have Propositions 9.18 and 9.19. No human has read it. Statement (M) itself is false for p = 101, 113 and 151 (counterexamples of 12–13 November 2026, computed exactly; the p = 113 counts were reproduced by referee 17 with its own code, the others are not refereed; see 9.9); for p ≤ 17 it holds by Theorems H and H′. The restricted form that Erdős's question would need (only the at most n sources coming from A) is false as well, and by a model checked against exact values the unplaceable share grows toward 100% (13 November; `restricted_M/`; confirmed with repairs by referee 17). Per-group weighted inequalities with a small loss are not ruled out. Its stronger variants (EX) and (EX=) were tested only at small sizes, and their status at the lengths of the counterexample was not examined. The inequality form of (EX=), Lemma 9.20 and the rest of the material on the greedy construction were added after the referee pass and are not refereed.
* Section 9.10 is new (12 November 2026). Lemma 9.24 and Proposition 9.25 have had one independent AI referee pass with its own code (referee 16: no error; wording repairs applied). No human has read them. Proposition 9.25 gives g(A, x) ≤ 2n + O(n / log n) only for sets whose elements with all prime factors below Y have at most three prime factors; the four-factor case is open.
* The corollaries depend on the hinge thresholds proved elsewhere. I have not checked those proofs. A literature search on 12 November 2026 found that Theorem R and its corollaries are anticipated by Ziming Wang's work of 21 October 2026; see the priority remark in Section 2.
* Theorem R is not formalised and has not been read by a human mathematician. It has had one independent referee pass by a separate AI agent that did not use my scripts. Verdict: correct with minor repairs, all applied in this version (the degenerate case S = ∅ with Y = 2, one unlabelled case distinction, and wording). The referee also recomputed the corollary arithmetic and checked the construction with its own exact brute force on about 77,800 small instances (n ≤ 7, M ≤ 143).
* Section 6 has had one independent AI referee pass (not a human). Verdict: Lemma M, its consequences and Corollary G are correct; the repairs it asked for are applied here (the definition of d(n), the scope of the (H_2) consequence, and the statement of where the full matching fails, which I had wrongly placed only at very large M). The referee rebuilt the construction with its own code on 14,032 covers and checked every window for M ≤ 16.
* The fractional test of Section 5 was not completed beyond M = 1050.

## 9. Towards the general problem: three partial results

*Added 10 November 2026, after Sections 1 to 8. Status: Sections 9.1 to 9.3 have had one independent AI referee pass (not a human), with its own code in `referee8/`; its verdict is at the end of 9.3 and its repairs are applied. Sections 9.4 and 9.5 were added after that pass; Theorem B in 9.5 follows at once from the refereed lemmas, and everything else in them is checked by computation only. Sections 9.6 (Theorem C) and 9.7 (Theorems D and E) were added last; each has its own status line and has had one referee pass. Theorem E proves the hinge inequality with threshold 2 for every 0/1 weight. None of this proves the conjecture, which needs the inequality for all weights between 0 and 1. Section 9.9, added on 11 November 2026, shows that this inequality, for all weights and with multiplicity, would follow from one matching statement without weights, Statement (M); (M) is proved for the primes p ≤ 17 (Theorems H and H′, not refereed), which gives the inequality for every weight supported on the primes up to 17, but is false for p = 101, 113 and 151 (counterexamples found on 12–13 November 2026; see the remark after the statement of (M) in 9.9), and so is the restricted form that the application to a set A of size n would need. Section 9.10, added on 12 November 2026, proves the bound 2n + O(n / log n) with no unproved hypothesis for every set whose elements with all prime factors below Y ≈ 2n have at most three prime factors counted with multiplicity (Proposition 9.25; one referee pass).*

### 9.1 Only the smooth elements cost more than two

Theorem R charges c window elements to every element of A without a prime factor ≥ Y, with Y ≈ cn. The threshold can be lower, and the price c is only paid for the elements below it. How low it can go depends on how many elements lie below it (condition (2)).

**Theorem R′.** Let c ≥ 2 be real and assume (H_c). Let A be a set of n integers ≥ 2 with largest element M, let x ≥ 0, and let Y ≥ 3 be an integer. Put S = {a ∈ A : P⁺(a) < Y}, s = |S|, T = A ∖ S, and for a prime p let T_{≤p} = {a ∈ T : P⁺(a) ≤ p}. Suppose that for every a ∈ T, with p = P⁺(a),

  p ≥ cs + π(Y − 1) + |T_{≤p}|.  (2)

Then g(A, x) < 2n + (c − 2)s + π(Y − 1) if S ≠ ∅, and g(A, x) ≤ 2n if S = ∅.

*Proof.* Step 1 of Section 3 is unchanged: it gives B_S ⊆ I with ∏S | ∏B_S and |B_S| < cs + π(Y − 1) when S ≠ ∅, and B_S = ∅ when S = ∅.

*Step 2′ (the parts a / P⁺(a)).* List T as a₁, …, a_t with P⁺(a₁) ≤ P⁺(a₂) ≤ … ≤ P⁺(a_t), and write p_i = P⁺(a_i), m_i = a_i / p_i. For i = 1, …, t in turn, if m_i > 1 choose γ(a_i), a multiple of m_i in I that is not in B_S and differs from every γ chosen before. There are at least ⌊M/m_i⌋ ≥ p_i multiples of m_i in I. The excluded elements number at most |B_S| + (i − 1) ≤ |B_S| + |T_{≤p_i}| − 1, because a₁, …, a_i all lie in T_{≤p_i}. By (2) and the bound on |B_S| (for S = ∅ it is |B_S| = 0 = cs) this is less than p_i, so a choice exists. What is used is only p_i ≥ |B_S| + |T_{≤p_i}|. Let Γ be the set of chosen γ's. It is disjoint from B_S and has at most t elements.

*Step 3′ (the single primes).* Let q ≥ Y be a prime and T_q = {a ∈ T : P⁺(a) = q}. As in the proof of Lemma M, Σ_{b ∈ I} v_q(b) ≥ v_q(M!) ≥ Σ_{a ∈ A} v_q(a) = Σ_{a ∈ T} v_q(m_a) + |T_q|, where m_a = a / P⁺(a); elements of S are not divisible by q. Call the pairs (b, i) with b ∈ I and 1 ≤ i ≤ v_q(b) the *units* of q. Reserve v_q(m_a) units at γ(a) for each a ∈ T with m_a > 1; this is possible because m_a | γ(a) and the γ(a) are distinct. At least |T_q| units are not reserved. Choose |T_q| of them and let U_q be the set of elements b that occur; |U_q| ≤ |T_q|.

Put B = B_S ∪ Γ ∪ ⋃_{q ≥ Y} U_q. For a prime q′ < Y the demand is Σ_{a ∈ S} v_{q′}(a) + Σ_{a ∈ T} v_{q′}(m_a); B_S supplies the first sum and the disjoint set Γ the second. For a prime q ≥ Y the demand is Σ_{a ∈ T} v_q(m_a) + |T_q|, and B contains that many distinct units of q (the reserved ones and the chosen ones). So ∏A | ∏B, and |B| ≤ |B_S| + t + Σ_q |T_q| = |B_S| + 2t. If S ≠ ∅ this is less than cs + π(Y − 1) + 2(n − s). ∎

Compared with Section 3, the multiples of the large primes are no longer fixed in advance (they are placed at the end by counting, as in Lemma M), so an element only has to avoid B_S and the elements chosen for numbers earlier in the list (those with a smaller or equal largest prime factor).

**Consequences.**

* *Theorem R, slightly sharpened.* If Y − π(Y − 1) ≥ cn then (2) holds, since cs + π(Y − 1) + |T_{≤p}| ≤ cs + (n − s) + π(Y − 1) ≤ cn + π(Y − 1) ≤ Y ≤ p. So in Theorem R the bound cn + π(Y − 1) can be replaced by 2n + (c − 2)s + π(Y − 1), where s is the number of elements of A with all prime factors below Y.
* **Corollary R′.** Let c ≥ 2 and assume (H_c). Let 0 ≤ θ ≤ 1, let Y be the least integer ≥ 3 with Y − π(Y − 1) ≥ (1 + (c − 1)θ)n, and suppose at most θn elements of A have all their prime factors below Y. Then g(A, x) < (2 + (c − 2)θ)n + π(Y − 1). (Condition (2): cs + π(Y − 1) + |T_{≤p}| ≤ n + (c − 1)s + π(Y − 1) ≤ Y ≤ p.)
* With the Lean-checked threshold c = 97/10 (which I did not re-verify) this needs no further hypothesis: **if at most θn elements of A have all prime factors below Y, the least integer with Y − π(Y − 1) ≥ (1 + 8.7θ)n, then g(A, x) ≤ (2 + 7.7θ)n + O(n / log n).** Here Y = (1 + 8.7θ)n (1 + O(1/log n)); the excess over (1 + 8.7θ)n decays slowly (for θ = 0 the ratio is 1.20 at n = 10³ and 1.09 at n = 10⁶). In particular, for every fixed ε > 0, g(A, x) ≤ (2 + o(1))n for every family of sets in which only o(n) elements have all prime factors ≤ (1 + ε)n.

So Erdős's question is now a question about sets in which a positive proportion of the elements have no prime factor larger than (1 + ε)n. Elements whose largest prime factor is at least Y cost two window elements each, where Y ≈ (1 + (c − 1)θ)n depends on the proportion θ of elements below Y; only for Y ≈ cn does this hold whatever the rest of the set looks like. (Example from the referee: if half of the elements have all prime factors below n/100 and the other half have largest prime factor between n and 2n, condition (2) fails for every Y ≤ 2n, and the theorem gives nothing better than Theorem R.) For the exact bound 2n, Corollary G gives the same kind of statement without any hinge inequality, under a stronger hypothesis.

### 9.2 The hinge inequality with 0/1 weights is a sieve inequality

Let P be a set of primes and let ω_P(m), Ω_P(m) be the number of prime factors of m in P without and with multiplicity. The hinge inequality (H_2) for the weight z_p = 1 on P and 0 elsewhere is

  (H_2[P])  Σ_{k ≤ M} (Ω_P(k) − 2)⁺ ≤ Σ_{b ∈ I} (Ω_P(b) − 1)⁺  for every M and every window I of M consecutive positive integers.

Chen's repository lists threshold 4 for 0/1 weights; I did not find threshold 2 there for any class of sets beyond a single prime, but I only read its README.

Fix M and I. Write N(d) for the number of multiples of d in I and ε_d = N(d) − ⌊M/d⌋ ∈ {0, 1}. Let S(I) be the number of b ∈ I with no prime factor in P, and S₀, S₁, S₂ the number of k ≤ M with Ω_P(k) = 0, = 1, ≥ 2. Put E = Σ_{p ∈ P} Σ_{j ≥ 1} ε_{p^j} (a finite sum) and E₁ = Σ_{p ∈ P} ε_p.

**Lemma 9.1 (identity).** Σ_{b ∈ I} (Ω_P(b) − 1)⁺ − Σ_{k ≤ M} (Ω_P(k) − 2)⁺ = E + S(I) − S₀ + S₂.

*Proof.* Σ_{b ∈ I} Ω_P(b) = Σ_{p, j} N(p^j) and Σ_{k ≤ M} Ω_P(k) = Σ_{p, j} ⌊M/p^j⌋, so the two differ by E. For an integer t ≥ 0, (t − 1)⁺ = t − [t ≥ 1] and (t − 2)⁺ = t − 2[t ≥ 2] − [t = 1]. Hence the left side equals E − (M − S(I)) + 2S₂ + S₁, and M = S₀ + S₁ + S₂. ∎

So (H_2[P]) for the window I says exactly

  S(I) ≥ S₀ − S₂ − E:

*a window contains at least as many integers free of P as the initial segment does, minus the number of k ≤ M with two or more prime factors in P counted with multiplicity, minus the number of prime powers of P that have an extra multiple in the window.* It is a lower-bound sieve statement for an arbitrary set of primes in an arbitrary interval.

**Corollary 9.1 (thick sets).** If S₂ ≥ S₀, then (H_2[P]) holds for every window of length M. (This is the 0/1 case of the "affine certificate" remark in Chen's repository.) Every set P that contains 2, 3 and 5 has S₂ ≥ S₀ for every M ≥ 4 (checked by the referee: by computation for M ≤ 60,000, and beyond that from S₀ ≤ 4M/15 + 8 and S₂ ≥ 412·⌊M/900⌋ for P = {2, 3, 5}, since adding primes lowers S₀ and raises S₂). This is why the weight Ω itself is harmless.

**Lemma 9.2.** Σ_{b ∈ I} (Ω_P(b) − 1)⁺ − Σ_{k ≤ M} (Ω_P(k) − 2)⁺ ≥ Σ_{b ∈ I} (ω_P(b) − 1)⁺ − Σ_{k ≤ M} (ω_P(k) − 2)⁺.

*Proof.* Σ_{b ∈ I} ω_P(b) = Σ_p N(p), so S(I) = M − Σ_p N(p) + Σ_{b ∈ I} (ω_P(b) − 1)⁺ = M − Σ_{k ≤ M} ω_P(k) − E₁ + Σ_{b ∈ I} (ω_P(b) − 1)⁺. Insert this into Lemma 9.1 and use M − S₀ + S₂ = S₁ + 2S₂ = Σ_{k ≤ M} min(Ω_P(k), 2): the left side equals (E − E₁) + Σ_{b ∈ I} (ω_P(b) − 1)⁺ − Σ_{k ≤ M} [ω_P(k) − min(Ω_P(k), 2)]. Now E ≥ E₁, and ω_P(k) − min(Ω_P(k), 2) ≤ (ω_P(k) − 2)⁺ (if ω_P(k) ≥ 2 both sides are ω_P(k) − 2; otherwise the left side is ≤ 0). ∎

**Lemma 9.3 (pairs).** For q < p in P let
σ(q, p) = #{b ∈ I : q is the smallest prime of P dividing b, and p | b},
τ(q, p) = #{k ≤ M : q is the smallest prime of P dividing k, p | k, and some r ∈ P with q < r < p divides k}.
Then Σ_{b ∈ I} (ω_P(b) − 1)⁺ = Σ_{q < p} σ(q, p) and Σ_{k ≤ M} (ω_P(k) − 2)⁺ = Σ_{q < p} τ(q, p).

*Proof.* If the primes of P dividing b are q₁ < q₂ < … < q_t with t ≥ 1, then b is counted in σ(q₁, q_l) for l = 2, …, t and in no other σ: t − 1 times. A number k with such primes is counted in τ(q₁, q_l) exactly for l = 3, …, t: t − 2 times if t ≥ 2, and not at all otherwise. ∎

**Lemma 9.4 (two bounds).** Let q < p in P and L = ⌊M/(qp)⌋. Then
(i) σ(q, p) ≥ L − Σ_{r ∈ P, r < q} (⌊L/r⌋ + 1), and
(ii) τ(q, p) ≤ Σ_{r ∈ P, q < r < p} ⌊L/r⌋.

*Proof.* (i) The multiples of qp in I are the numbers qp·j with j in a set of N(qp) ≥ L consecutive integers; fix L consecutive ones. For such j, the number b = qp·j has q as its smallest prime from P unless some r ∈ P with r < q divides j, and L consecutive integers contain at most ⌊L/r⌋ + 1 multiples of r. (ii) A number k counted by τ(q, p) is qp·u with u ≤ L, and the prime r divides u. ∎

**Theorem A (thin sets).** If Σ_{p ∈ P} 1/p ≤ 1/2, then σ(q, p) ≥ τ(q, p) for all q < p in P, and therefore (H_2[P]) holds for every M and every window of M consecutive positive integers.

*Proof.* Let q < p in P and L = ⌊M/(qp)⌋. If no r ∈ P with q < r < p satisfies r ≤ L, then τ(q, p) = 0 by (ii). Otherwise there is such an r, so L ≥ r ≥ q + 1. The number of primes below q is 0 for q = 2 and at most (q − 1)/2 for odd q (the prime 2 and the odd numbers from 3 to q − 2), hence at most (L − 2)/2. By Lemma 9.4,

  σ(q, p) − τ(q, p) ≥ L − (L − 2)/2 − Σ_{r ∈ P, r < p, r ≠ q} ⌊L/r⌋ ≥ L/2 + 1 − L Σ_{r ∈ P} 1/r ≥ 1.

Lemmas 9.2 and 9.3 give (H_2[P]). ∎

The proof only uses Σ 1/r ≤ 1/2 over the r ∈ P below p other than q, for pairs q < p that have a third prime of P between them.

**Lemma 9.5 (one anchor).** For every a ∈ P,
Σ_{b ∈ I} (Ω_P(b) − 1)⁺ − Σ_{k ≤ M} (Ω_P(k) − 2)⁺ ≥ #{k ≤ M : a | k, ω_P(k) ≥ 2} − Σ_{k ≤ M, a ∤ k} (ω_P(k) − 2)⁺.

*Proof.* Σ_{b ∈ I} (ω_P(b) − 1)⁺ ≥ Σ_{b ∈ I, a | b} (ω_P(b) − 1) = Σ_{p ∈ P, p ≠ a} N(ap) ≥ Σ_{p ≠ a} ⌊M/(ap)⌋ = Σ_{k ≤ M, a | k} (ω_P(k) − 1). Subtract Σ_{k ≤ M} (ω_P(k) − 2)⁺ and use Lemma 9.2; for a | k, (ω_P(k) − 1) − (ω_P(k) − 2)⁺ = [ω_P(k) ≥ 2]. ∎

Only the lower bounds N(d) ≥ ⌊M/d⌋ are used here. More generally any forest on the vertex set P gives a bound of this kind, and the star at the smallest prime is the best forest.

### 9.3 What these results do not reach

* **The gap for 0/1 weights.** Theorem A covers Σ 1/p ≤ 1/2. Corollary 9.1 covers sets with S₂ ≥ S₀; for a set of primes spread over a long range this happens roughly when Σ 1/p ≥ 1.15 (if the number of prime factors from P behaved like a Poisson variable with mean λ, the condition would be e^(−λ)(2 + λ) ≤ 1). In between, and for sets that are thick only on part of their range, neither argument applies. (Section 9.5 narrows this: a condition on M and P alone, Theorem B, covers every set tested, but it is not proved in general.)
* **Why a pair-by-pair proof cannot work in general.** σ(q, p) counts the integers free of the primes of P below q in a window of length about M/(qp), and τ(q, p) counts such integers in the initial segment of the same length that have one further prime factor in P between q and p. When P contains all primes below q, a short window can contain far fewer such integers than the initial segment (the counting fact C′ of Section 7.5 is the first instance, and in general this is the phenomenon behind Jacobsthal's function and Maier's theorem). Then σ < τ for some pairs, although the total still works out because the same window elements carry additional small prime factors and are counted in other pairs. An explicit case, found by the referee and confirmed with `hinge01.py`: P the nine primes up to 23, M = 7,429, x = 3,690,649, (q, p) = (17, 23) gives σ = 0 < τ = 1, while (H_2[P]) holds in that window with 4,406 to spare. This is the same obstacle as in Section 7, in a cleaner form.
* **General weights.** Nothing in this section applies to weights strictly between 0 and 1. I do not know a reduction of (H_2) to its 0/1 case: averaging over random 0/1 weights goes the wrong way on the right-hand side.
* **What would be needed.** For 0/1 weights: one argument that combines the forced coincidences among multiples of small products (Theorem A) with the surplus that thick sets have (Corollary 9.1), with no loss in the constant. For Erdős's question, by Theorem R′ and Section 3: the fractional cover bound (2 + o(1))s, in every window of length at least their maximum, for sets of s integers all of whose prime factors are below Cs, for some fixed C > 2. (Take Y the largest y for which at least y/C elements of A have all prime factors below y.)

**Referee.** Sections 9.1 to 9.3 have had one independent AI referee pass (not a human), with its own code in `referee8/`. Verdict: no error and no gap in any numbered statement (Theorem R′, its consequences, Lemmas 9.1 to 9.5, Corollary 9.1, Theorem A), each re-derived by hand. It found that my commentary claimed more than the theorems give in four places, and asked for four wording repairs; all eight are applied above. The overstatements were: that elements with a prime factor above about n cost two "whatever the rest of the set looks like" (false in general; true above Y ≈ cn, and above Y ≈ (1 + (c − 1)θ)n when only a proportion θ of the elements lies below Y); the threshold "(1 + o(1))n" (it must be (1 + ε)n for a fixed ε); "about (1 + 8.7θ)n" (the threshold is Y, which is larger by a factor 1 + O(1/log n)); and the last reduction in this subsection (primes below Cs with C > 2, in a window that may be much longer than the largest element). Its computations: Lemmas 9.1 to 9.5 on 162,834 instances with exact arithmetic; Theorem A for every thin set inside the primes up to 23 in every window for every M ≤ 8,000 (14.7 billion windows, smallest σ − τ equal to 6 where the proof promises 1); an exact search for a failure of (H_2[P]) for M ≤ 40 (2.6 billion residue classes, none; smallest ratio of the two sides 2.06) and a heuristic one for M ≤ 600 (none; smallest ratio 1.67); and the combinatorial part of Theorem R′ on 25,534 small instances, where the construction never failed when p ≥ |B_S| + |T_{≤p}| held and did fail in 75 cases where it was missed by one. Not checked by it: any hinge threshold (H_c), Step 1 of Theorem R′ beyond a hand check, and (H_2[P]) between the thin and thick cases.

**Checks by computation** (`hinge01.py`). On 1,414 instances (M up to 1,500; random sets P of up to 14 primes with Σ 1/p ≤ 1/2, ≤ 1, ≤ 3; windows at the origin, at random residues, centred on a common multiple, and with residues chosen greedily to keep the multiples of different primes apart): the identity of Lemma 9.1 held exactly every time, (H_2[P]) never failed, the pair inequality σ ≥ τ never failed, and the bound of Lemma 9.5 never failed. The combinatorial part of Theorem R′ was tested by the referee (see above); I did not test it separately.

### 9.4 Two exact decompositions, and an induction that almost closes

*Added after the referee pass of 9.1 to 9.3. Checked by computation only; not refereed. Nothing here is a new theorem about windows; it records how far one natural line of proof gets and where it stops.*

Notation as in 9.2. For a set R of primes and L ≥ 0 let z₀(L; R) be the number of u ≤ L not divisible by any prime of R, and z₂(L; R) the number of u ≤ L divisible by at least two distinct primes of R. Write Z(J; R) for the number of elements of a set J of consecutive integers not divisible by any prime of R, and P_{<q} = {p ∈ P : p < q}.

**Lemma 9.6 (peeling one prime at a time).** For q ∈ P let ℓ = ⌊M/q⌋, let I/q = {b/q : b ∈ I, q | b}, and

U_q = #{j ∈ I/q : some prime of P_{<q} divides j},  z₂*(ℓ) = #{u ≤ ℓ : Ω_{P_{<q}}(u) ≥ 2},  e_q = Σ_{j ≥ 2} ε_{q^j}.

Then Σ_{b ∈ I} (Ω_P(b) − 1)⁺ − Σ_{k ≤ M} (Ω_P(k) − 2)⁺ = Σ_{q ∈ P} [ U_q − z₂*(⌊M/q⌋) + z₀(⌊M/q²⌋; P_{<q}) + e_q ].

*Proof.* Let D(P) = E + S(I) − S₀ + S₂ be the right side of Lemma 9.1, so D(∅) = 0. Let q be the largest prime of P and P′ = P ∖ {q}. Passing from P′ to P, S(I) decreases by the number of P′-free elements of I/q; S₀ decreases by z₀(ℓ; P′); S₂ increases by the number of k ≤ M with Ω_{P′}(k) ≤ 1 and Ω_P(k) ≥ 2, which is #{u ≤ ℓ : Ω_{P′}(u) = 1} + z₀(⌊M/q²⌋; P′); and E increases by Σ_{j ≥ 1} ε_{q^j}. Since I/q has ℓ + ε_q elements and ℓ = z₀(ℓ; P′) + #{u ≤ ℓ : Ω_{P′}(u) = 1} + z₂*(ℓ), the change of D is U_q − z₂*(ℓ) + z₀(⌊M/q²⌋; P′) + e_q. Induct on |P|. ∎

(The same identity holds for any ordering of P, with "the primes before q" in place of P_{<q}.)

So (H_2[P]) holds in the window I as soon as, for every q ∈ P, **among the multiples of q in the window, at least as many have a smaller prime factor from P as there are u ≤ M/q with two prime factors from the smaller primes of P.** For a single window J of length ℓ and a set Q of primes this "level shift" reads Z(J; Q) ≤ #{u ≤ ℓ : Ω_Q(u) ≤ 1}: an *upper* bound for the number of integers free of Q in an interval, which is the direction in which sieve methods work in every interval. That is the gain over Lemma 9.3, whose terms need lower bounds. The cost: for Q the set of all primes up to ℓ the level shift says that an interval of length ℓ contains at most π(ℓ) + 1 integers with no prime factor ≤ ℓ. That is the second Hardy–Littlewood conjecture, known only with the constant 2 (Montgomery–Vaughan), and by the tuple quoted in Section 6 it fails by one at ℓ = 3,241. So for thick sets this term-by-term route is exactly as hard as improving the Brun–Titchmarsh bound, and the proof of the 0/1 case has to use Corollary 9.1 there instead.

**An induction on the window length.** Put Δ(I; P) = Σ_{b ∈ I} (ω_P(b) − 1)⁺ − Σ_{k ≤ M} (ω_P(k) − 2)⁺. By Lemma 9.2, Δ ≥ 0 implies (H_2[P]). Two exact identities:

(T) Z(I; P) = z₀(M; P) − z₂(M; P) − E₁ + Δ(I; P) (from the proof of Lemma 9.2);
(P) Δ(I; P) = Σ_{q < p} [ Z(I/(qp); P_{<q}) − z₀(L; P_{<q}) + z₀(L; P_{<p} ∖ {q}) ], with L = ⌊M/(qp)⌋ (Lemma 9.3, since τ(q, p) = z₀(L; P_{<q}) − z₀(L; P_{<p} ∖ {q})).

Suppose Δ ≥ 0 is known for all shorter windows. Applying (T) to a block of L cofactors and the set P_{<q}, where at most |P_{<q}| primes can have an extra multiple, the pair (q, p) contributes at least z₀(L; P_{<p} ∖ {q}) − z₂(L; P_{<q}) − |P_{<q}| to (P). So Δ(I; P) ≥ 0 follows for every window of length M if either

* z₂(M; P) ≥ z₀(M; P) (then (T) gives Δ ≥ 0 directly; this is the thick case), or
* **(D)** for every pair q < p in P such that some r ∈ P with q < r < p has r ≤ L: z₀(L; P_{<p} ∖ {q}) ≥ z₂(L; P_{<q}) + |P_{<q}|.

Both conditions are statements about the integers up to M; no window appears in them. In the Poisson model of 9.3 the first reads e^(−λ)(2 + λ) ≤ 1, and the main terms of (D) are the opposite inequality at a smaller scale. So in that model the two cases meet exactly, at λ ≈ 1.146, and nothing is lost in the constant. What is lost is the term |P_{<q}|.

**What the computer says** (`hinge02.py`, `hinge03.py`, `hinge03b.py`).

* Lemma 9.6 held exactly in 1,191 instances (M ≤ 700; random sets, bands of consecutive primes, all primes up to a bound, all primes), and the level shift itself never failed in 24,255 terms.
* The dichotomy "thick or (D)" held in all 273,378 instances with P any set of at least three primes up to 31 and M ≤ 300, and in 60,000 random instances with M ≤ 1,500.
* It **fails** for sets made of all primes in a band: in 148 of 2,928 non-thick instances of that kind, by 1 to 3. The smallest example found: M = 8,914, P = {3, 5, 7, 11, 13, 17, 19, 23}, pair (17, 23), L = 22, where the left side of (D) is 6 and the right side 7.

In those failing instances the pair inequality σ ≥ τ itself is true (for the example it follows from a union bound), so nothing is refuted. What is missing is a lower bound, valid in every window of length L, for the number of integers free of a set Q of primes below L that is sharper than "z₀ − z₂ − |Q|" when L is only a few times larger than the largest prime of Q. For sets Q containing all small primes no such bound can hold (Jacobsthal), but those are thick. Whether the induction can be closed with a better bound for the remaining sets, I do not know.

### 9.5 A criterion without windows (Theorem B), and what is left of the 0/1 case

*Added 10 November 2026 after 9.4. Theorem B is an immediate consequence of Lemmas 9.2 to 9.4, which were refereed; it has not been refereed separately. The rest of this subsection is computation and a conjecture.*

For q < p in P put L = ⌊M/(qp)⌋ and

  lower(q, p) = max(0, L − Σ_{r ∈ P, r < q} (⌊L/r⌋ + 1)).

**Theorem B.** If

  (S)  Σ_{q < p in P} lower(q, p) ≥ Σ_{k ≤ M} (ω_P(k) − 2)⁺,

then (H_2[P]) holds in every window of M consecutive positive integers.

*Proof.* By Lemma 9.4 (i), and because σ(q, p) ≥ 0, σ(q, p) ≥ lower(q, p) in every window. Sum over the pairs and use Lemma 9.3 and then Lemma 9.2. ∎

Condition (S) mentions only M and P: it is a statement about the integers up to M, and for given M and P it is a finite computation. Theorem A is the special case in which every pair satisfies its own inequality. An equivalent form: (S) holds if and only if Σ_{p ∈ P} Ψ(⌊M/p⌋; P_{<p}) ≥ 0, where for a set Q of primes

  Ψ(ℓ; Q) = Σ_{q ∈ Q} ( ⌊ℓ/q⌋ − Σ_{r ∈ Q, r < q} (⌊ℓ/(qr)⌋ + 1) )⁺ − z₂(ℓ; Q).

(The first sum is a lower bound, valid in every window of length ℓ, for the number of elements divisible by some prime of Q; and Σ_{k ≤ M} (ω_P(k) − 2)⁺ = Σ_{p ∈ P} z₂(⌊M/p⌋; P_{<p}), because a number with primes q₁ < … < q_t from P is counted once for each of q₃, …, q_t.)

**Thick sets, with exact constants.** For integers x ≥ 0 and m ≥ 3, min(x, 2) ≥ (4/(m+1))·x − (4/(m(m+1)))·C(x, 2). (The right side is 2x(2m + 1 − x)/(m(m+1)); it is at most 2 because (x − m)(x − m − 1) ≥ 0 for integers, and at most x because 2(2m + 1 − x) ≤ 4m ≤ m(m + 1) for x ≥ 1.) With T₁ = Σ_{p ∈ P} ⌊M/p⌋ = Σ_{k ≤ M} ω_P(k) and T₂ = Σ_{q < p} ⌊M/(qp)⌋ = Σ_{k ≤ M} C(ω_P(k), 2) this gives: **if 4T₁/(m+1) − 4T₂/(m(m+1)) ≥ M for some integer m ≥ 3, then z₂(M; P) ≥ z₀(M; P)**, hence S₂ ≥ S₀ and Corollary 9.1 applies. For m = 3 the condition is T₁ − T₂/3 ≥ M.

**What the computer says** (`hinge04.py`, `hinge05.py`).

* (S) held in **every** instance tested in which its right side is positive: all 82,173 such instances with P a set of at least three primes up to 31 and M ≤ 300; 450 random instances with M ≤ 40,000; 1,379 instances with P all primes in a band (a, b], b ≤ 1,000 and M ≤ 3,000,000; 1,488 instances with bands tuned to have Σ 1/p between 0.6 and 1.6. These include the band sets on which condition (D) of 9.4 fails.
* Among the instances that are not thick, the smallest ratio of the two sides of (S) was 2.55 (P the primes from 7 to 937, M = 3,000,000, where z₀ = 932,550 and z₂ = 927,685).
* For P the set of all primes the ratio is 2.08, 1.78, 1.61 at M = 10⁴, 10⁵, 10⁶. It decreases by about 0.17 for each factor 10, so (S) should fail for the set of all primes somewhere near M = 10⁹ to 10¹⁰. That set is thick, so Corollary 9.1 covers it; but it shows that (S) alone is not the whole answer.
* Term by term: in all instances that are not thick, every single term Ψ(⌊M/p⌋; P_{<p}) was non-negative (none negative among 542,287 terms), although the instances (⌊M/p⌋, P_{<p}) themselves are sometimes thick. And for arbitrary ℓ and Q: whenever (ℓ, Q) is not thick, Ψ(ℓ; Q) ≥ 0 (no exception among 859,484 pairs).

**Conjecture (arithmetic dichotomy).** For every M ≥ 1 and every finite set P of primes, z₂(M; P) ≥ z₀(M; P) or (S) holds.

By Corollary 9.1 and Theorem B this would prove (H_2) for all 0/1 weights. It is a statement about the integers up to M only. In the Poisson model the first alternative holds for λ ≥ 1.146 and the second for λ ≤ about 3.3, so the two overlap widely; the difficulty in proving it is not the constant but uniformity over all sets of primes, in particular the "+1 for each smaller prime" in lower(q, p) for pairs with L only a few times q, and the fact that the hypothesis lives at scale M while the terms Ψ live at the scales M/p.

What is proved towards it: the second alternative when Σ 1/p ≤ 1/2 (Theorem A), and the first under the explicit conditions above (roughly Σ 1/p ≥ 1.27 when few primes of P are close to M). Section 9.6 goes further by a different route: it proves the 0/1 case outright when the primes of P other than the smallest have Σ 1/p ≤ 1, and replaces (S) by a sharper condition. General weights remain untouched.

### 9.6 Theorem C: the 0/1 case when Σ 1/p ≤ 1, by induction on the window length

*Added 10 November 2026 after 9.5. Status: checked by computation and by one independent referee (referee 9), who found no error in Lemmas 9.7 to 9.9, Proposition 9.10 or Theorem C and asked for the repairs of wording recorded at the end of this subsection, all of which have been made.*

This subsection proves (H_2[P]) for a larger class of sets than Theorem A. The proof is an induction on the length of the window. It uses the windows of length ⌊M/(qp)⌋ formed by the cofactors of the multiples of qp, and an exact identity (Lemma 9.8) that converts the statement for a shorter window into a lower bound for the number of its elements free of a set of primes.

**Notation.** P is a finite set of primes (primes above M do not matter: removing them does not change the left side of (H_2[P]) and can only lower the right side). ω = ω_P. For a window I of M consecutive positive integers,

  Δ(I; P) = Σ_{b ∈ I} (ω(b) − 1)⁺ − Σ_{k ≤ M} (ω(k) − 2)⁺.

By Lemma 9.2, Δ(I; P) ≥ 0 implies (H_2[P]) for I. For a set R of primes and L ≥ 0 let z₀(L; R), z₁(L; R), z₂(L; R) be the numbers of u ≤ L divisible by exactly 0, exactly 1, at least 2 distinct primes of R. For a finite set J of integers let Z(J; R) be the number of its elements divisible by no prime of R. For d ≥ 1 let I/d = {b/d : b ∈ I, d | b}, a set of N(d) ≥ ⌊M/d⌋ consecutive integers. For q < p in P put L_{qp} = ⌊M/(qp)⌋, P_{<q} = {r ∈ P : r < q} and n_q = |P_{<q}|.

**Lemma 9.7 (two levels).** Δ(I; P) = Σ_{q < p in P} [ Z(I/(qp); P_{<q}) − z₁(L_{qp}; P_{<q}) ].

*Proof.* Numbers with at most one prime from P lie in no I/(qp) and are counted in no z₁(L_{qp}; P_{<q}); they contribute 0 to both sides. Let b ∈ I have the primes q₁ < … < q_t from P, t ≥ 2. Given qp | b, the cofactor b/(qp) is divisible by no prime of P below q exactly when q = q₁. So b is counted in Z(I/(qp); P_{<q}) for the t − 1 pairs (q₁, q_j), j ≥ 2, and for no others. Let k ≤ M have the primes q₁ < … < q_t from P. Given qp | k, exactly one prime of P below q divides k/(qp) exactly when q = q₂. So k = qp·u is counted in z₁(L_{qp}; P_{<q}) for the pairs (q₂, q_j), j ≥ 3: that is (t − 2)⁺ pairs; and every u ≤ L_{qp} counted there arises from k = qpu ≤ M. ∎

**Lemma 9.8.** Let J be a set of L ≥ 1 consecutive positive integers and Q a finite set of primes. Then

  Z(J; Q) = z₀(L; Q) − z₂(L; Q) − E₁(J; Q) + Δ(J; Q),

where E₁(J; Q) = Σ_{r ∈ Q} (N_J(r) − ⌊L/r⌋) is the number of primes of Q with one more multiple in J than in [1, L]; 0 ≤ E₁(J; Q) ≤ |Q|.

*Proof.* Z(J; Q) = L − #{j ∈ J : ω_Q(j) ≥ 1} = L − Σ_{j ∈ J} ω_Q(j) + Σ_{j ∈ J} (ω_Q(j) − 1)⁺. Here Σ_{j ∈ J} ω_Q(j) = Σ_{r ∈ Q} N_J(r) = Σ_{u ≤ L} ω_Q(u) + E₁, and Σ_{j ∈ J} (ω_Q(j) − 1)⁺ = Δ(J; Q) + Σ_{u ≤ L} (ω_Q(u) − 2)⁺. So Z(J; Q) = Σ_{u ≤ L} [1 − ω_Q(u) + (ω_Q(u) − 2)⁺] − E₁ + Δ(J; Q), and 1 − t + (t − 2)⁺ is 1, 0, −1 for t = 0, t = 1, t ≥ 2. ∎

**Lemma 9.9.** Σ_{q < p} (2 z₀(L_{qp}; P_{<q}) − L_{qp}) = Σ_{q < p} L_{qp} − Σ_{k ≤ M, ω(k) ≥ 1} (ω(k) − 1)(ω(k) − 2).

*Proof.* Let k ≤ M have t ≥ 1 primes from P, q₁ < … < q_t. It is counted in L_{qp} (as k = qp·u with u ≤ L_{qp}) for each of its C(t, 2) pairs, and in z₀(L_{qp}; P_{<q}) exactly for the t − 1 pairs with q = q₁. So it contributes 2(t − 1) − C(t, 2) on the left and C(t, 2) − (t − 1)(t − 2) on the right, and both equal (t − 1)(4 − t)/2. ∎

**Proposition 9.10 (the inductive bound).** Let 𝒫 be a family of finite sets of primes that contains P_{<q} whenever it contains P and q ∈ P. Let M ≥ 1 and suppose Δ(J; Q) ≥ 0 for every Q ∈ 𝒫 and every window J of fewer than M consecutive positive integers. Let P ∈ 𝒫. Split the pairs q < p in P with L_{qp} ≥ 1 into two sets 𝒢 and 𝒢′ in any way, and let s(q, p) be any real numbers on these pairs with Σ s(q, p) = Σ_{k ≤ M, ω(k) ≥ 1} (ω(k) − 1)(ω(k) − 2). Then for every window I of length M,

  Δ(I; P) ≥ Σ_{(q,p) ∈ 𝒢} (L_{qp} − n_q − s(q, p)) + Σ_{(q,p) ∈ 𝒢′} (L_{qp} − δ(q, p) − s(q, p)),

where δ(q, p) = z₀(L_{qp}; P_{<q}) − z₂(L_{qp}; P_{<q}). (The value of the right side does not depend on s, only on the split: it is Σ L_{qp} − Σ_k (ω(k) − 1)(ω(k) − 2) − Σ_𝒢 n_q − Σ_𝒢′ δ(q, p). The numbers s serve only to check the sign term by term. The best split puts (q, p) in 𝒢 exactly when n_q ≤ δ(q, p).)

*Proof.* By Lemma 9.7, Δ(I; P) = Σ_{q < p} c(q, p) with c(q, p) = Z(I/(qp); P_{<q}) − z₁(L_{qp}; P_{<q}). A pair with L_{qp} = 0 has c ≥ 0. Let L = L_{qp} ≥ 1 and Q = P_{<q}. Trivially c(q, p) ≥ −z₁(L; Q). Also I/(qp) contains a set J of exactly L consecutive integers, L < M and Q ∈ 𝒫, so by Lemma 9.8 and the hypothesis

  Z(I/(qp); Q) ≥ Z(J; Q) ≥ z₀(L; Q) − z₂(L; Q) − n_q,

and therefore c(q, p) ≥ z₀ − z₂ − z₁ − n_q = 2z₀(L; Q) − L − n_q. Use this on 𝒢 and the trivial bound on 𝒢′, and write −z₁ = (2z₀ − L) − (z₀ − z₂):

  Δ(I; P) ≥ Σ_{𝒢 ∪ 𝒢′} (2z₀(L_{qp}; P_{<q}) − L_{qp}) − Σ_𝒢 n_q − Σ_{𝒢′} δ(q, p).

By Lemma 9.9 (pairs with L_{qp} = 0 contribute nothing to either side of it) the first sum equals Σ (L_{qp} − s(q, p)). ∎

**Theorem C.** Let P be a finite set of primes with smallest element p₁, and λ = Σ_{p ∈ P} 1/p. Suppose that

 (a) λ − 1/p₁ ≤ 1, or
 (b) (2/3)(λ − 1/q) + n_q/q ≤ 1 for every q ∈ P.

Then Δ(I; P) ≥ 0, and hence (H_2[P]) holds, for every M ≥ 1 and every window I of M consecutive positive integers. In particular this is so whenever Σ_{p ∈ P} 1/p ≤ 1.

*Proof.* Let 𝒫 be the family of all finite sets of primes satisfying (a), or the family of those satisfying (b), together with the empty set. Each family contains P_{<q} with P: in case (a) P_{<q} is empty or has the same smallest element and a smaller sum; in case (b) λ decreases and the numbers n_r for r < q do not change. Δ(J; ∅) = 0. We prove Δ(I; P) ≥ 0 for all P ∈ 𝒫 by induction on M, using Proposition 9.10 with 𝒢 = {(q, p) : L_{qp} ≥ q} and 𝒢′ = {(q, p) : 1 ≤ L_{qp} < q}. It suffices to show that every term of the bound is non-negative. Write L = L_{qp}.

*Case (a).* Let s(q, p) be the sum of ω(k) − 2 over the k ≤ M that have q as their smallest prime from P and are divisible by p. A number k with t ≥ 2 primes q₁ < … < q_t is counted for the t − 1 pairs (q₁, q_j), so the total is Σ (t − 1)(t − 2) as required. Each unit of s(q, p) is a pair (k, r) with r a prime of P dividing k other than q and p; then r > q and qpr | k, so

  s(q, p) ≤ Σ_{r ∈ P, r > q, r ≠ p} ⌊L/r⌋.

If (q, p) ∈ 𝒢′, then L < q < r for all these r, so s(q, p) = 0 and the term is L − δ(q, p) ≥ 0 (because δ ≤ z₀ ≤ L). If (q, p) ∈ 𝒢 and q is the i-th smallest element of P, then n_q = i − 1 ≤ L(i − 1)/q ≤ L Σ_{j=2}^{i} 1/p_j, since L ≥ q and each of these i − 1 terms 1/p_j is at least 1/q. Hence n_q + s(q, p) ≤ L(λ − 1/p₁ − 1/p) < L.

*Case (b).* Let s(q, p) be the sum of 2(ω(k) − 2)/ω(k) over the k ≤ M divisible by qp with ω(k) ≥ 3. A number with t ≥ 3 primes contributes 2(t − 2)/t to each of its C(t, 2) pairs, in total (t − 1)(t − 2). Since 2/ω(k) ≤ 2/3,

  s(q, p) ≤ (2/3) Σ_{r ∈ P, r ≠ q, p} ⌊L/r⌋ ≤ (2/3) L (λ − 1/q − 1/p).

If (q, p) ∈ 𝒢, then n_q ≤ L n_q/q, so L − n_q − s(q, p) ≥ L [1 − n_q/q − (2/3)(λ − 1/q)] ≥ 0 by (b). If (q, p) ∈ 𝒢′, every u ≤ L is smaller than q, so the primes of P dividing k = qpu are q, p and the w(u) = ω_{P_{<q}}(u) primes of P_{<q} dividing u. Thus s(q, p) = Σ_{u ≤ L, w(u) ≥ 1} 2w(u)/(2 + w(u)), while L − δ(q, p) = z₁ + 2z₂ = Σ_{u ≤ L} min(w(u), 2), and 2w/(2 + w) ≤ min(w, 2) for w ≥ 1. ∎

(For an infinite set P satisfying (a) or (b) with a convergent sum, apply the theorem to the primes of P up to M: that set satisfies the same condition, and by the first sentence of the Notation it gives (H_2[P]) for windows of length M.)

**Remarks.**

* Condition (a) says that the reciprocals of the primes of P other than the smallest sum to at most 1. It holds for the set of all primes up to 23 (the sum from 3 to 23 is 0.99896), which is the set for which the pair-by-pair inequality of 9.3 fails. So the induction is genuinely stronger than Theorem A, whose range it doubles.
* Condition (b) allows Σ 1/p up to 3/2 when the primes are so large or so sparse that n_q/q is negligible. For a set of primes all at least 11, n_q/q is at most 0.2212, so (b) holds when Σ 1/p ≤ 1.16; for the consecutive primes from 11 on it holds up to the prime 3,251, where Σ 1/p = 1.177.
* Theorem B is not needed for this: the bound used in Proposition 9.10 is at least as strong as the union bound behind condition (S), because z₀ − z₂ ≥ L − Σ_r ⌊L/r⌋.

**What Proposition 9.10 gives in general.** Take 𝒫 to be the family of all finite sets of primes. The induction is on the statement "Δ(I; P) ≥ 0 for every window I of length M and every finite P"; (H_2) for all 0/1 weights then follows by Lemma 9.2. The statement holds for all M provided that for every M and every finite P

  z₂(M; P) ≥ z₀(M; P)  or  B*(M; P) := Σ_{q < p, L_{qp} ≥ 1} max( −z₁(L_{qp}; P_{<q}), 2z₀(L_{qp}; P_{<q}) − L_{qp} − n_q ) ≥ 0.

(B* is the bound of Proposition 9.10 for the best split. If the first alternative holds then, by Lemma 9.8 with J = I, Δ(I; P) = Z(I; P) + E₁(I; P) + z₂(M; P) − z₀(M; P) ≥ 0 for every window of length M, with no induction hypothesis. Note that this needs z₂ ≥ z₀ counted with distinct primes, which is what the explicit test of 9.5 proves; the inequality S₂ ≥ S₀ of Corollary 9.1 is weaker and would not do.) Both alternatives are statements about the integers up to M, and no property has to be inherited by the smaller instances, because the induction runs over all sets at once. With 𝒢 = {L_{qp} ≥ q} and the s of case (a), the second alternative held in every instance tested in which the first fails (`hinge06.py`, including bands of primes with Σ 1/p up to 1.6), with room: for example the bound is 178 for the primes from 3 to 23 at M = 793 (where z₀ = 265, z₂ = 218 and Σ (ω − 2)⁺ = 43). The count of instances is 178,832. In the Poisson model the first alternative holds for λ ≥ 1.146 and the second for λ ≤ about 2.5 (the root 2.557 of −λ²/2 + 2λ − 2 + 2e^{−λ}; this figure ignores the costs Σ_𝒢 n_q and Σ_𝒢′ δ, which are boundary effects the model does not see).

**What is still missing.** A proof of that dichotomy for all P. Theorem C gives the second alternative for Σ_{p ≠ p₁} 1/p ≤ 1 and under (b); Section 9.5 gives the first under the explicit condition T₁ − T₂/3 ≥ M and its relatives. The sets in between are, for example, all primes in a band (a, b] with a ≥ 7: for a = 7 those with Σ 1/p between about 1.18 and 1.27, and the lower end rises with a (condition (b) reaches Σ 1/p = 1.190 for the primes from 13, 1.217 from 19, 1.233 from 29, 1.261 from 53). And nothing here applies to weights strictly between 0 and 1.

**Checks by computation** (`hinge06.py`, `hinge07.py`). Lemma 9.9 and the bound s(q, p) ≤ Σ ⌊L/r⌋ held exactly in 178,832 instances (all sets of at least two primes up to 31 for M ≤ 150 in steps, random sets, bands, tuned bands, sets with Σ 1/p just below 1). The bound of Proposition 9.10 (with 𝒢 = {L_{qp} ≥ q} and the s of case (a)), and the bound z₂ − z₀, were compared with the true Δ in 19,461 windows (random residues, centred on a common multiple, residues chosen to keep multiples apart): Δ was never smaller. In the 128,694 of these instances with Σ 1/p ≤ 1 every term of the bound was non-negative, as the proof says. In a separate run of 3,000 instances (89,244 pairs), 2,964 satisfied (a) and 2,274 satisfied (b), and under each hypothesis every term of the corresponding bound was non-negative; the inequalities used for case (b) held for every pair, whatever the set.

**Referee** (referee 9, 10 November 2026; report in `referee9/REPORT.md`, with its own scripts and logs in `referee9`). The referee was given the text of this subsection without the test results above, together with Lemmas 9.1 and 9.2. Verdict: no error and no counterexample; Lemmas 9.7, 9.8, 9.9, Proposition 9.10 and both cases of Theorem C are correct, each re-derived by hand and checked by the referee's own programs. The referee's computations: Lemmas 9.7 and 9.8 in 296,010 windows exhaustively and 5,500 more with large or special x; every window position for all sets of primes up to 19 with M ≤ 300 and for 1,527 sets of primes up to 41 with M ≤ 120 (about 19.3 thousand million windows), where Δ was never negative and the bound of Proposition 9.10 never exceeded the smallest Δ; the term-by-term claims of Theorem C for all 16,383 sets of primes up to 43 at every M ≤ 6,000, for 168 bands at every M ≤ 300,000 and for 2,982 random sets at every M ≤ 60,000, and exactly at the boundary of (a) and (b) for every M ≤ 10⁶; no negative term under the hypotheses, and negative terms do occur outside them (so the hypotheses are not idle). The referee found one gap, in the paragraph "What Proposition 9.10 gives in general" (it did not say why z₂ ≥ z₀ gives Δ ≥ 0, nor that the induction is on Δ ≥ 0), and eight points of wording; all are repaired above (the parenthesis after the dichotomy, the definition of B*, the remark that s need not be non-negative, the letter δ in place of d, the range of the bands, the remark on infinite P, the first sentence of the proof of Lemma 9.7, the caveat on the Poisson figure). Not checked by the referee, because it was not in the text given: Sections 9.3 to 9.5 and the figure 1.27. The dichotomy itself is not proved; the referee searched for a counterexample to it (bands with Σ 1/p from 1.10 to 1.35 at sampled M up to 3·10⁸) and found none.

### 9.7 Theorem E: threshold 2 for every 0/1 weight

*Added 10 November 2026 after 9.6. Status: checked by computation and by one independent AI referee (referee 10, not a human), who found no error in any step and asked only for the repairs of wording recorded at the end of this subsection, all of which have been made. It has not been read by a mathematician.*

The induction of 9.6 loses because its hypothesis for the shorter windows is only "Δ ≥ 0". Here the hypothesis is the lower bound itself. Then the loss of a pair (q, p) is at most the number n_q of smaller primes plus the loss of the shorter instance, and the total loss can be bounded by an explicit count: it is at most the number of k ≤ M with two or more primes from P. This gives the 0/1 case for every set of primes, with no condition on the set and no case distinction. The notation is that of 9.6.

**Lemma 9.11.** Σ_{q < p} z₀(L_{qp}; P_{<q}) = Σ_{k ≤ M} (ω(k) − 1)⁺ and Σ_{q < p} z₁(L_{qp}; P_{<q}) = Σ_{k ≤ M} (ω(k) − 2)⁺. Hence

  Σ_{q < p} [ z₀(L_{qp}; P_{<q}) − z₁(L_{qp}; P_{<q}) ] = z₂(M; P).

*Proof.* For a pair q < p the map u ↦ k = qpu is a bijection from the integers u ≤ L_{qp} onto the multiples of qp up to M, and a prime r < q divides u exactly when it divides k. So u is counted in z₀(L_{qp}; P_{<q}) exactly when q is the smallest prime of P dividing k. A number k ≤ M with the primes q₁ < … < q_t from P is therefore counted for the pairs (q₁, q_j), j ≥ 2, which is (t − 1)⁺ pairs. The second identity was shown in the proof of Lemma 9.7. The difference of (t − 1)⁺ and (t − 2)⁺ is 1 if t ≥ 2 and 0 otherwise. ∎

**Definition (the loss).** For an integer M ≥ 0 and a finite set P of primes define Λ(M; P) by recursion on M:

  Λ(M; P) = Σ_{q < p in P, L_{qp} ≥ 1} min( z₀(L_{qp}; P_{<q}),  n_q + Λ(L_{qp}; P_{<q}) ).

The recursion is well founded because L_{qp} ≤ M/6 < M. The sum is empty, and Λ = 0, when no two primes of P have product ≤ M; in particular Λ(M; ∅) = 0. A pair whose smaller prime q is the smallest prime of P contributes 0, because then n_q = 0 and P_{<q} = ∅. Clearly Λ ≥ 0. Only the primes of P up to M/2 enter; for an infinite set P we put Λ(M; P) = Λ(M; P ∩ [1, M]), and likewise for the quantity U of Lemma 9.12.

**Theorem D.** For every finite set P of primes, every M ≥ 1 and every window I of M consecutive positive integers,

  Δ(I; P) ≥ z₂(M; P) − Λ(M; P).

*Proof.* By induction on M. Let M ≥ 1 and suppose the statement holds for all smaller lengths, for all finite sets of primes and all windows. By Lemma 9.7, Δ(I; P) = Σ_{q < p} c(q, p) with c(q, p) = Z(I/(qp); P_{<q}) − z₁(L_{qp}; P_{<q}). A pair with L_{qp} = 0 has z₁ = 0 and c ≥ 0. Let L = L_{qp} ≥ 1 and Q = P_{<q}.

First, c(q, p) ≥ −z₁(L; Q), because Z ≥ 0.

Second, I/(qp) consists of at least L consecutive positive integers; let J be L consecutive ones among them. Since L < M the induction hypothesis gives Δ(J; Q) ≥ z₂(L; Q) − Λ(L; Q). By Lemma 9.8 and E₁(J; Q) ≤ |Q| = n_q,

  Z(I/(qp); Q) ≥ Z(J; Q) = z₀(L; Q) − z₂(L; Q) − E₁(J; Q) + Δ(J; Q) ≥ z₀(L; Q) − n_q − Λ(L; Q),

so c(q, p) ≥ z₀(L; Q) − z₁(L; Q) − (n_q + Λ(L; Q)).

The larger of the two lower bounds is z₀(L; Q) − z₁(L; Q) − min(z₀(L; Q), n_q + Λ(L; Q)). Summing over the pairs with L_{qp} ≥ 1 and using Lemma 9.11 (pairs with L_{qp} = 0 contribute nothing to its sums) gives Δ(I; P) ≥ z₂(M; P) − Λ(M; P). No separate base case is needed: when no pair has L_{qp} ≥ 1 the argument uses no hypothesis and gives Δ ≥ 0 = z₂ − Λ. ∎

In words: every window of length L contains at least z₀(L; Q) − |Q| − Λ(L; Q) integers free of Q.

*Related work (added 12 November 2026, from a short search, not checked against the full paper).* The decomposition behind Theorem D, splitting by pairs q < p and sieving the cofactor window by the primes below q, is essentially the exact recurrence that Costello and Watts use for Jacobsthal bounds of primorials ("A computational upper bound on Jacobsthal's function", arXiv:1208.5342, Theorem 3.4 and Theorem 4.4). Their version is for primorials and computational. The closed form z₀ − |Q| − Λ with Λ ≤ z₂, for an arbitrary finite set of primes, was not found there or elsewhere. Any write-up should cite Costello and Watts. Quantitatively the bound is weak for dense Q, where Λ is close to z₂ and the bound is close to the union bound (`708/applications_survey/NOTES.md`, Sections 2.5 and 3).

**Lemma 9.12 (unrolling the recursion).** For a set D ⊆ P with an even number |D| ≥ 2 of elements and ∏D ≤ M put r_D = min D, L_D = ⌊M/∏D⌋ and

  m_D = min( n_{r_D}, z₀(L_D; P_{<r_D}) ),

and let U(M; P) be the sum of m_D over all such D. Then Λ(M; P) ≤ U(M; P).

*Proof.* First, U satisfies U(M; P) = Σ_{q < p, L_{qp} ≥ 1} [ min(n_q, z₀(L_{qp}; P_{<q})) + U(L_{qp}; P_{<q}) ]. Indeed, let p > q be the two largest elements of D and D′ = D ∖ {q, p} ⊆ P_{<q}; ∏D ≤ M forces L_{qp} ≥ 1. If D′ = ∅ then m_D is the first term. If D′ ≠ ∅ then |D′| is even and ≥ 2, min D′ = r_D, ∏D ≤ M is equivalent to ∏D′ ≤ L_{qp}, ⌊L_{qp}/∏D′⌋ = ⌊M/∏D⌋, and the primes of P_{<q} below r_D are the primes of P below r_D; so m_D is the term of D′ in U(L_{qp}; P_{<q}). Conversely every pair with L_{qp} ≥ 1 and every admissible D′ ⊆ P_{<q} arise exactly once. Now Λ ≤ U follows by induction on M from min(a, b + c) ≤ min(a, b) + c for c ≥ 0 (used with c = Λ(L_{qp}; P_{<q}) ≥ 0):

  Λ(M; P) ≤ Σ [ min(z₀(L_{qp}; P_{<q}), n_q) + Λ(L_{qp}; P_{<q}) ] ≤ Σ [ min(z₀(L_{qp}; P_{<q}), n_q) + U(L_{qp}; P_{<q}) ] = U(M; P). ∎

**Lemma 9.13 (counting the loss).** U(M; P) ≤ z₂(M; P).

*Proof.* We construct an injection from the set of pairs (D, i), D as in Lemma 9.12 and 1 ≤ i ≤ m_D, into the set of k ≤ M with ω(k) ≥ 2. For D as in Lemma 9.12 let

  V(D) = { u : 1 ≤ u ≤ L_D, every prime factor of u is smaller than r_D, and at most one prime of P divides u }.

*V(D) has at least m_D elements.* If L_D < r_D, every u ≤ L_D has all its prime factors below r_D, and the primes of P dividing it lie in P_{<r_D}; so V(D) contains every u ≤ L_D free of P_{<r_D}, and |V(D)| ≥ z₀(L_D; P_{<r_D}) ≥ m_D. If L_D ≥ r_D, then V(D) contains 1 and the n_{r_D} primes of P below r_D (each is at most L_D, is its own only prime factor, and is divisible by exactly one prime of P); so |V(D)| ≥ n_{r_D} + 1 > m_D.

*The map.* Let v₁ < v₂ < … be the elements of V(D) and send (D, i) to k = ∏D · v_i. Then k ≤ ∏D · L_D ≤ M, and k is divisible by the |D| ≥ 2 primes of D, so ω(k) ≥ 2.

*It is injective.* Let k = ∏D · v with v ∈ V(D). All prime factors of v are smaller than min D, so the prime factors of k that are ≥ min D are exactly the elements of D, each with multiplicity one; in other words, the |D| largest prime factors of k, counted with multiplicity, are the elements of D. Suppose also k = ∏D′ · v′ with v′ ∈ V(D′). If |D′| = |D| then D′ = D (both are the |D| largest prime factors of k), hence v′ = v and the indices agree. If |D′| > |D|, then D consists of the |D| largest elements of D′, and D′ ∖ D consists of at least two primes of P, all of which divide k/∏D = v. That contradicts "at most one prime of P divides v". ∎

**Theorem E.** For every set P of primes, every M ≥ 1 and every window I of M consecutive positive integers,

  Σ_{b ∈ I} (ω_P(b) − 1)⁺ − Σ_{k ≤ M} (ω_P(k) − 2)⁺ ≥ z₂(M; P) − Λ(M; P) ≥ z₂(M; P) − U(M; P) ≥ 0,

and therefore (H_2[P]) holds. That is: **the hinge inequality with threshold 2 holds for every weight with all z_p ∈ {0, 1}.**

*Proof.* For finite P this is Theorem D, Lemma 9.12 and Lemma 9.13, followed by Lemma 9.2. For infinite P apply the finite case to the primes of P up to M: the primes above M divide no k ≤ M, so removing them changes neither Σ_{k ≤ M} (Ω_P(k) − 2)⁺ nor z₂, Λ, U, and can only lower the left side of the inequality (and Σ_{b ∈ I} (Ω_P(b) − 1)⁺). ∎

**Remarks.**

* *Example.* P = {2, 3, 5}, M = 30. Here z₂ = 8 (the numbers 6, 10, 12, 15, 18, 20, 24, 30). The only pair with n_q ≥ 1 is (3, 5), with L = 2, P_{<3} = {2}, z₀(2; {2}) = 1, so Λ = U = 1; the injection sends its unit to 15. Theorem D gives Δ ≥ 7; the true value is 8 in every window (the length is a period).
* *Where the earlier attempts lost.* Proposition 9.10 is the same induction with the hypothesis Δ(J; Q) ≥ max(0, z₂ − z₀) for the shorter windows; it loses min(z₀, z₂) per pair instead of n_q + Λ. Condition (D) of 9.4 and condition (S) of 9.5 are bounds for a single level. Theorems A, B and C and the "thick" criterion are now special cases as far as the truth of (H_2[P]) is concerned; they are kept as a record, and because their proofs are independent of this one.
* *What Theorem E does not do.* It says nothing about weights with some z_p strictly between 0 and 1, which Theorem R needs. So it does not prove any new bound for g(n); Erdős's question remains open. The step from 0/1 weights to all weights is now the whole remaining difficulty of the approach through the hinge inequality.
* *The bound of Theorem D is attained.* For P = {2, 3} and M = 6 the smallest Δ over all windows is 1 = z₂ − Λ.

**Checks by computation** (`hinge08.py`, `hinge09.py`, `hinge10.py`).

* Λ was computed exactly in 178,067 instances: all 2,036 sets of at least two primes up to 31 for 87 values of M up to 142; random sets of primes up to 1,000 with M ≤ 60,000; all primes in a band (a, b] with b ≤ 1,000 and M ≤ 300,000; bands tuned to Σ 1/p between 0.6 and 1.6; all primes above a (a ≤ 100) up to M, for M up to 100,000. In every instance Λ ≤ z₂; the largest ratio Λ/z₂ was 0.93, in an instance without products of three primes up to M. The bound z₂ − Λ was compared with the true Δ in 15,768 windows (random residues, centred on a common multiple, residues chosen to keep multiples apart): Δ was never smaller.
* Every window position: for all sets of 2 to 6 primes up to 23 with product at most 250,000 and M = 1, …, 60, 77, 90, 105, 120, 143, 150 (25,938 pairs (P, M)) the minimum of Δ over all positions of the window modulo ∏P was computed. It was never below z₂ − Λ.
* The injection of Lemma 9.13 was built explicitly in 324 instances (random sets of up to 8 primes below 200 and six bands, M ≤ 9,000): |V(D)| ≥ m_D always, the images were distinct, at most M, had at least two primes from P, and their number was U. In 785 further instances with M up to 300,000, Λ ≤ U ≤ z₂ (largest U/z₂ 0.93).
* For a single smaller prime q the loss Σ_p min(…) of the pairs (q, p) can exceed the number of k ≤ M with ω(k) ≥ 2 and smallest prime q (`hinge09.py`); so the inequality Λ ≤ z₂ is not true "prime by prime", and the injection has to move numbers between different q.

**Referee** (referee 10, 10 November 2026; report in `referee10/REPORT.md`, with its own scripts and logs in `referee10`). The referee was given the text of this subsection without the remarks and the test results, together with Lemmas 9.1, 9.2, 9.7 and 9.8, was told to assume a hidden mistake and look for it, and read nothing else in the folder. Verdict: "I found no error: Theorem E is proved by the text as written." Every step of Lemma 9.11, the definition of Λ, Theorem D, Lemmas 9.12 and 9.13 and Theorem E, and of the four earlier lemmas as used here, was re-derived by hand. The referee's own computations, written from the definitions: the minimum of Δ over every window position in 438,228 pairs (P, M) (all 533 sets of primes up to 29 with product at most 10⁵ at every M ≤ 400; larger products up to 3.7·10⁷ with M up to 49,997), never below z₂ − Λ and equal to it in 32,230 cases; Λ ≤ U ≤ z₂ and the explicit injection in about 111,500 instances (about 101 million images, all distinct, at most M and with two primes from P), including all primes up to 47 at M = 111,547,669 and sets of 78,498 primes at M = 10⁶; and the inequality (H_2[P]) itself, with multiplicities, in about 53,600 windows found by an adversarial search over residues (bands of primes without 2, 3, 5 and Σ 1/p from 0.84 to 1.60, M up to 10⁷), in 50,985 windows around a common multiple, and by brute force over every x < 1.2·10⁷ for 20 small sets. No violation anywhere. Four cosmetic points were raised and are repaired above (Λ and U for infinite P; Λ ≥ 0 said explicitly; "can be counted exactly" replaced by "can be bounded by an explicit count"; x is an integer). Two observations of the referee: U < z₂ strictly whenever z₂ > 0 (the product of the two smallest primes of P is never an image), so Δ ≥ 1 in every window as soon as two primes of P have product at most M; and Lemma 9.13 has no spare constant (for the primes in (y, 2y] and M ≈ 4y², U/z₂ tends to 1). Not checked by the referee: anything outside the text given, in particular how (H_2[P]) is used in Sections 2 and 3; minima over all windows for sets with product above 3.7·10⁷ (there only searched); no formal machine verification.

### 9.8 Weights between 0 and 1: an exact recursion, a criterion without windows, and what is missing

*Added 11 November 2026 after 9.7. Status: new; the proofs of Lemmas 9.14 and 9.15, Propositions 9.16 and 9.17 and Theorem F are checked by computation only; an independent referee pass was started and stopped unfinished, so they are **not refereed**. This subsection does **not** prove (H_2) for general weights. It proves a lower bound for every weight that involves only the integers up to M (Theorem F), which was non-negative in every case computed, and it reduces the general case to two statements that I could not prove (Conjectures 1 and 2).*

**Setting.** P is a finite set of primes and z_p ∈ (0, 1] for p ∈ P (primes of weight 0 are left out). In this subsection the weight is taken **without multiplicity**: w(n) = Σ_{p ∈ P, p | n} z_p. (The inequality (H_2) of Section 2 is for Σ_p z_p v_p(n). For 0/1 weights Lemma 9.2 passes from one to the other; for fractional weights its proof does not work, see the last remark.) For Q ⊆ P write w_Q(n) = Σ_{q ∈ Q, q | n} z_q and Q_{<q} = {r ∈ Q : r < q}. For a finite set J of positive integers and a real τ ≥ 0 let

  N_J(τ; Q) = #{v ∈ J : w_Q(v) > τ},  N_L(τ; Q) = N_{{1, …, L}}(τ; Q),

and put Δ_z(I) = Σ_{b ∈ I} (w(b) − 1)⁺ − Σ_{k ≤ M} (w(k) − 2)⁺ for a window I of length M. As before J/q = {v/q : v ∈ J, q | v} and L_p = ⌊M/p⌋.

**Lemma 9.14 (the prime at which the weight passes τ).** For every finite set J of positive integers and every τ ≥ 0,

  N_J(τ; Q) = Σ_{q ∈ Q} #{v ∈ J/q : τ − z_q < w_{Q_{<q}}(v) ≤ τ}.

*Proof.* Let v₀ ∈ J have the primes q₁ < … < q_m from Q, and s_i = z_{q_1} + … + z_{q_i}. If w_Q(v₀) = s_m > τ there is exactly one i with s_{i−1} ≤ τ < s_i, and otherwise none. For q = q_i and v = v₀/q the primes of Q_{<q} dividing v are q₁, …, q_{i−1} (a prime r < q divides v₀ if and only if it divides v₀/q), so w_{Q_{<q}}(v) = s_{i−1}, and the condition τ − z_q < s_{i−1} ≤ τ is the condition s_{i−1} ≤ τ < s_i. ∎

For J = {1, …, L} the set J/q is {1, …, ⌊L/q⌋}. Write B_q(L, τ; Q) = #{u ≤ ⌊L/q⌋ : τ − z_q < w_{Q_{<q}}(u) ≤ τ}; so N_L(τ; Q) = Σ_q B_q(L, τ; Q).

**Lemma 9.15 (the top level).** Δ_z(I) = Σ_{p ∈ P} ∫_{1−z_p}^{1} [ N_{I/p}(τ; P_{<p}) − N_{L_p}(τ + 1; P_{<p}) ] dτ, and Σ_{p ∈ P} ∫_{1−z_p}^{1} [ N_{L_p}(τ; P_{<p}) − N_{L_p}(τ + 1; P_{<p}) ] dτ = Σ_{k ≤ M} min((w(k) − 1)⁺, 1).

*Proof.* For real s ≥ 0 and 0 < z ≤ 1, (s + z − 1)⁺ − (s − 1)⁺ is the length of (s, s + z] ∩ (1, ∞), which is ∫_{1−z}^{1} [s > τ] dτ. Let b have the primes q₁ < … < q_m from P and partial sums s_i as above. Then (w(b) − 1)⁺ = Σ_i [(s_{i−1} + z_{q_i} − 1)⁺ − (s_{i−1} − 1)⁺] = Σ_i ∫_{1−z_{q_i}}^{1} [s_{i−1} > τ] dτ, and s_{i−1} = w_{P_{<q_i}}(b/q_i). Summing over b ∈ I gives Σ_p ∫_{1−z_p}^{1} N_{I/p}(τ; P_{<p}) dτ. The same computation with s − 1 in place of s gives Σ_{k ≤ M} (w(k) − 2)⁺ = Σ_p ∫_{1−z_p}^{1} N_{L_p}(τ + 1; P_{<p}) dτ. The second statement is the first identity for I = {1, …, M} together with (t − 1)⁺ − (t − 2)⁺ = min((t − 1)⁺, 1). ∎

**Definition (two-sided losses).** For an integer L ≥ 0, a real τ ≥ 0 and Q ⊆ P define λ⁻(L, τ; Q) and λ⁺(L, τ; Q) by recursion on L, with L′ = ⌊L/q⌋ and Q′ = Q_{<q}:

  λ⁻(L, τ; Q) = min( N_L(τ; Q),  Σ_{q ∈ Q, q ≤ L} min( B_q(L, τ; Q),  [τ ≥ z_q] λ⁻(L′, τ − z_q; Q′) + λ⁺(L′, τ; Q′) ) ),

  λ⁺(L, τ; Q) = min( L − N_L(τ; Q),  Σ_{q ∈ Q} min( L′ + 1 − B_q(L, τ; Q),  1 + [τ ≥ z_q] λ⁺(L′, τ − z_q; Q′) + λ⁻(L′, τ; Q′) ) ).

(L′ < L, so the recursion is well founded; both are 0 for L = 0; for q > L the term of q in λ⁺ is 1.)

**Proposition 9.16 (two-sided bound).** For every set J of L consecutive positive integers, every τ ≥ 0 and every Q ⊆ P,

  N_L(τ; Q) − λ⁻(L, τ; Q) ≤ N_J(τ; Q) ≤ N_L(τ; Q) + λ⁺(L, τ; Q).

*Proof.* By induction on L; for L = 0 there is nothing to prove. The first entries of the two outer minima are the trivial bounds 0 ≤ N_J ≤ L. For q ∈ Q the set J/q consists of L′ + ε_q consecutive positive integers with ε_q ∈ {0, 1}; let J″ be L′ consecutive ones among them (J″ = ∅ if L′ = 0). Write β_q(·) for the number of elements v of a set with τ − z_q < w_{Q′}(v) ≤ τ. Then β_q(J″) ≤ β_q(J/q) ≤ β_q(J″) + 1, and

  β_q(J″) = N_{J″}(τ − z_q; Q′) − N_{J″}(τ; Q′) if τ ≥ z_q,  β_q(J″) = L′ − N_{J″}(τ; Q′) if τ < z_q

(in the second case every element has w_{Q′} ≥ 0 > τ − z_q). The same formulas hold for {1, …, L′} and give B_q. By the induction hypothesis for the length L′ < L, applied to N_{J″}(τ − z_q; Q′) and to N_{J″}(τ; Q′),

  β_q(J/q) ≥ β_q(J″) ≥ B_q − [τ ≥ z_q] λ⁻(L′, τ − z_q; Q′) − λ⁺(L′, τ; Q′),  and β_q(J/q) ≥ 0;

  β_q(J/q) ≤ β_q(J″) + 1 ≤ B_q + 1 + [τ ≥ z_q] λ⁺(L′, τ − z_q; Q′) + λ⁻(L′, τ; Q′),  and β_q(J/q) ≤ L′ + 1.

Sum over q ∈ Q and use Lemma 9.14 for J and for {1, …, L}. (For q > L one has L′ = 0 and B_q = 0; such q contribute at least 0 and at most 1.) ∎

**Theorem F (a lower bound that does not involve the window).** For every window I of length M,

  Δ_z(I) ≥ GAIN(M; P, z) − LOSS(M; P, z),

where GAIN = Σ_{k ≤ M} min((w(k) − 1)⁺, 1) and LOSS = Σ_{p ∈ P} ∫_{1−z_p}^{1} λ⁻(L_p, τ; P_{<p}) dτ. Consequently Σ_{k ≤ M} (w(k) − 2)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺ holds in **every** window of length M as soon as LOSS(M; P, z) ≤ GAIN(M; P, z), which is a statement about the integers up to M only.

*Proof.* I/p contains L_p consecutive positive integers J″, so N_{I/p}(τ; P_{<p}) ≥ N_{J″}(τ; P_{<p}) ≥ N_{L_p}(τ; P_{<p}) − λ⁻(L_p, τ; P_{<p}) by Proposition 9.16. Insert this into the first identity of Lemma 9.15 and use the second. ∎

If all weights are multiples of 1/D, the functions of τ involved are constant on each interval [j/D, (j+1)/D), so GAIN and LOSS are finite sums and the criterion is a finite computation. For 0/1 weights (D = 1) the recursion is that of Theorem D with two additional trivial caps, and LOSS ≤ Λ(M; P).

**What the computer says about Theorem F** (`hinge12.py`, `hinge14.py`).

* *The bound is correct.* For each D ∈ {1, 2, 3, 4, 6}: all sets of 2 to 6 primes up to 23 with product at most 120,000, two random weight vectors with denominator D each, and nine values of M up to 120 (6,498 cases per D; every window position). The bound GAIN − LOSS never exceeded the true minimum of Δ_z.
* *The bound was never negative.* Not in those 32,490 cases, and not in 440 larger instances (up to 45 primes below 400, M up to 20,000, D ≤ 4, weights uniform, random, two-valued, increasing or decreasing with the prime). In instances where no k ≤ M has w(k) > 2 the bound is often exactly 0, and it must be, because Δ_z can then vanish.
* The same holds for the plain recursion that keeps only the caps B_q (the direct analogue of Λ): LOSS ≤ GAIN in 520 instances, with equality in some.

**Conjecture 1.** LOSS(M; P, z) ≤ GAIN(M; P, z) for every M, every finite P and all weights z_p ∈ (0, 1].

By Theorem F this would prove (H_2) for all weights taken without multiplicity. For 0/1 weights it is Lemmas 9.12 and 9.13. I could not extend the injection of Lemma 9.13: for fractional weights a pair (q, p) has two kinds of descendants (the weight of q may or may not be enough to pass the level), the same product of primes is reached along several paths of the recursion, and the caps B_q have to be used in a regime where L_{qp} ≥ q.

**A cleaner statement that would also be enough.** Write P⁺(n) for the largest prime factor of n.

**Conjecture 2 (dominance).** Let Q be a finite set of primes with weights z_q > 0, τ ≥ 0, L ≥ 1, and J a set of L consecutive positive integers. Then

  #{v ∈ J : w_Q(v) > τ} ≥ #{u ≤ L : w_Q(u) > τ, and P⁺(u) ∉ Q or P⁺(u)² | u}.

**Conjecture 3 (matching).** Let Q be a finite set of primes, L ≥ 1, J a set of L consecutive positive integers, and X_Q(L) the set of k ≤ L such that P⁺(k) ∉ Q or P⁺(k)² | k (with 1 ∈ X_Q(L)). Then there is an injection φ : X_Q(L) → J such that every prime of Q dividing k divides φ(k).

**Proposition 9.17.** (a) Conjecture 3 for (Q, L, J) implies Conjecture 2 for (Q, L, J) and all weights and all τ. (b) If Conjecture 2 holds for all sets P_{<p} (p ∈ P) with the weights z, all τ and all lengths, then Δ_z(I) ≥ 0 for every window I of every length M; that is, (H_2) holds for the weight z taken without multiplicity.

*Proof.* (a) Every u counted on the right of Conjecture 2 lies in X_Q(L), and φ(u) ∈ J is divisible by every prime of Q dividing u, so w_Q(φ(u)) ≥ w_Q(u) > τ; φ is injective.

(b) Fix p ∈ P, write Q = P_{<p} and call u *top-simple* if P⁺(u) ∈ Q and P⁺(u)² ∤ u. As in the proof of Theorem F, N_{I/p}(τ; Q) ≥ #{u ≤ L_p : w_Q(u) > τ, u not top-simple}. Hence the integrand in Lemma 9.15 is at least

  #{u ≤ L_p : τ < w_Q(u) ≤ τ + 1} − #{u ≤ L_p : w_Q(u) > τ, u top-simple}.

Integrated and summed over p, the first term gives Σ_{k ≤ M} min((w(k) − 1)⁺, 1) by Lemma 9.15. In the second term, for a top-simple u ≤ L_p the number k = pu ≤ M has largest prime factor p, which divides it once, and the largest prime factor of k/p is in P and divides k once; so (p, u) is determined by k, and all primes of P dividing u are below p, whence w(k) = z_p + w_Q(u). The contribution of (p, u) is the length of {τ ∈ (1 − z_p, 1] : w_Q(u) > τ}, which is min(z_p, (w(k) − 1)⁺) ≤ min((w(k) − 1)⁺, 1). So Δ_z(I) ≥ Σ_{k ≤ M, k not of this form} min((w(k) − 1)⁺, 1) ≥ 0. ∎

Conjecture 3 contains no weights. It is not the matching of Section 6, which fails at M = 3241: there every composite k must go to a multiple of k/p for a prime p, here k need only go to an element carrying the primes of Q that divide k, and the numbers whose largest prime factor is a prime of Q dividing them once are not matched at all. For Q the set of all primes up to L/2, for which Section 6 fails, X_Q(L) consists of 1 and the numbers whose largest prime factor is repeated. For one level, τ < min z_q, Conjecture 2 says that a window covers at least as many integers as [1, L] does apart from those whose largest prime factor is a prime of Q dividing them once; this case is true, by Theorem D and the argument of Lemma 9.13 (the loss of coverage is at most Σ_q min(z₀(⌊L/q⌋; Q_{<q}), n_q + Λ(⌊L/q⌋; Q_{<q})), and the q-th term is at most the number of v ≤ L/q with all prime factors below q).

**What the computer says about Conjectures 2 and 3** (`hinge15.py`, `hinge16.py`, `hinge17.py`, `hinge18.py`).

* Conjecture 2 over every window position: for all sets of 1 to 5 primes up to 19 with product at most 60,000, integer multiples of 1/D as weights (D = 1; D = 2 and D = 3 with two random weight vectors per set), twelve lengths L ≤ 140 and every level τ, the minimum of the left side over all positions of the window was never below the right side (71,196 cases). The band form that an induction on the largest prime of Q needs, #{v ∈ J : a ≤ w(v) ≤ b} ≥ #{u ≤ L : a ≤ w(u) ≤ b, P⁺(u) ≥ y} − #{u ≤ L : w(u) > b, P⁺(u) < y} for y > max Q, held in all 1,050,048 cases tried.
* Conjecture 2 from the recursion: at every one of 9,987 nodes (L, τ, Q) visited by the recursion of Theorem F in 290 instances (D ≤ 4), λ⁻(L, τ; Q) was at most the number of top-simple u ≤ L with w_Q(u) > τ, which is the loss allowed by Conjecture 2; and in 19,569 branches the q-th term of λ⁻ was at most the number of v ≤ L/q with all prime factors below q and w_{Q_{<q}}(v) > τ − z_q. For the plain recursion (caps B_q only) the first of these failed once (19 against 18), so the trivial caps matter.
* Conjecture 3: a maximum matching was computed for every window position, for all subsets of the primes up to 13 with product at most 2310 and 13 lengths up to 64 (715 pairs (Q, L), 268,814 windows), and for 3,900 sampled and structured windows with up to 9 primes below 100 and L up to 260. A saturating matching existed every time.

**Remarks.**

* *Why the induction of 9.7 does not carry over as it stands.* In Proposition 9.16 the loss λ⁻ at one level needs the gain λ⁺ at the next and conversely, and each branch has up to two descendants. For 0/1 weights there is one descendant and one level, the recursion is Λ, and the two potentials (numbers with a simple largest prime factor in Q; numbers whose two largest prime factors are distinct primes of Q) can overlap without harm. For fractional weights the two descendants of a branch need disjoint sets of integers to be charged to, and the simple potentials are too large for that; in 288 of 2,220 such branches the sum of the two recursive terms exceeded what Conjecture 2 allows and only the cap B_q saved the inequality (`hinge16.py`).
* *Level by level it is false.* The stronger statement "#{b ∈ I : w(b) > τ} ≥ #{k ≤ M : w(k) > τ + 1} for every τ" would give (H_2) at once, but for 0/1 weights and small τ it is the statement of 9.4 that fails by Hensley–Richards. Conjecture 2 avoids this because the numbers with a simple largest prime factor in Q are left out on the right.
* *Multiplicity.* For fractional weights I do not know how to pass from w to Σ_p z_p v_p(n). The proof of Lemma 9.2 uses that a number b with a repeated prime of P has ω_P(b) ≥ 1, which is the threshold; with z_p < 1 a prime power p^i has w = z_p < 1 and the argument loses 1 − z_p for each such b. The recursion itself can probably be run with the prime powers of P as moduli, but I have not done it.
* *What this means for Erdős's question.* By linear programming duality (as in Section 3), (H_2) for all weights with multiplicity is the statement that for every set K of distinct integers up to M and every window I of length M there are numbers 0 ≤ y_b ≤ 1 (b ∈ I) with Σ_b y_b ≤ 2|K| and Σ_b y_b v_p(b) ≥ Σ_{k ∈ K} v_p(k) for every prime p: the fractional form of g(n) ≤ 2n. (Weights above 1 need not be considered: lowering z_p to 1 changes the right side of the dual by at least as much as the left, because the window contains at least as many factors p as {1, …, M}.) The 0/1 weights are the cuts of a flow problem, and Theorem E gives exactly its integral solution: all prime factors of all k ≤ M except two per k can be assigned to distinct prime factors of window elements, the same prime to the same prime, leaving at least one prime factor of every window element unused. That is weaker than the fractional cover, in which a window element serves all its primes at once.

### 9.9 One matching statement, without weights, that would give the hinge inequality for every weight (with multiplicity)

*Added 11 November 2026 after 9.8. Status: Theorem G below is an implication. Theorem G, Proposition 9.18 and Proposition 9.19 have had one independent AI referee pass (referee 12, not a human; report in `referee12/REPORT.md`): no error found in any of the three, and the repairs of wording it asked for are made. A second session had re-derived Theorem G independently and checked every identity with its own program (`check_M/check_M.py`). Statement (M), on which everything rests, is **not proved** in general; it is proved only for the primes p ≤ 17 (Theorems H and H′ near the end of this subsection, not refereed). It passed every computer test (below). So this subsection does not solve the problem; it replaces the three conjectures of 9.8, and the open question of multiplicity, by one statement about integers in which no weight appears.*

**Notation.** p is a prime. An integer is *p-smooth* if all its prime factors are smaller than p (1 is p-smooth) and *p-rough* if all its prime factors are at least p (1 is p-rough). Every n ≥ 1 is uniquely m_p(n) · t with m_p(n) p-smooth and t p-rough; m_p(n) is the *p-smooth part* of n. P⁺(n) is the largest prime factor (P⁺(1) = 1).

**Statement (M).** For every prime p, every L ≥ 1 and every set J of L consecutive positive integers there is an injection

  φ : { u ≤ L : P⁺(u) ≥ p } → J  with  m_p(u) | φ(u) for every u.

In words: the numbers up to L that have a prime factor ≥ p can be sent to distinct elements of the window, each to a multiple of its own p-smooth part. The numbers left out are exactly the p-smooth ones. (If J has more than L elements the statement follows from the one for L consecutive elements of J.)

**Statement (M) is false (added 12 November 2026; computed exactly. The p = 113 counts at L = 3·10¹⁸ were later reproduced exactly by referee 17 with its own code; the other cases are not refereed).**

*The counterexample.*
* Take p = 113 and L = 3·10¹⁸.
* Let N be divisible by q^e > L for every prime q < 113, for example N = ∏_{q<113} q^{⌈log_q L⌉+1}.
* Let J = N + [−a, a′], with a = ⌊(L − 1)/2⌋ and a′ = L − 1 − a.
* Let X = ⌊L/1356⌋ = 2,212,389,380,530,973, and take the up-set {113-smooth m > X}.

Then:
* the u ≤ L that are not 113-smooth and have m_113(u) > X number S = **214,941,171,975**;
* the b ∈ J with m_113(b) > X number only H = **214,744,268,486**.

A source u has to go to a multiple of m_113(u), and every such multiple has 113-smooth part greater than X. So (M) needs H ≥ S, and here it fails by 196,903,489. The same up-set fails at L = 10¹⁹, by 1,888,244,167. At L = 2·10¹⁸ it still holds: the share of the allowance used is 0.9955. For p = 151 it fails at L = 10¹⁹, where the share is 1.060.

*How it was computed* (`settle_M/`; `NOTES.md` there).
* For the centred window, m_p(N + i) = m_p(|i|) for 0 < |i| ≤ a′, and N itself is a host. Put G(y) = #{u ≤ y : m_p(u) > X}. Then H = G(a) + G(a′) + 1, and S = G(L) − (Ψ(L) − Ψ(X)), where Ψ counts p-smooth numbers.
* For L/X < p² the rough numbers below L/X are 1 and the primes ≥ p. So G(y) = (Ψ(y) − Ψ(X))⁺ + Σ_{primes r ≥ p} (Ψ(y/r) − Ψ(X))⁺, which needs only values of Ψ.
* Ψ was counted exactly by meet in the middle: smooth numbers over the small primes against smooth numbers over the large primes.
* Checks:
  * the formula against a direct count on the actual integers of CRT-built windows at small L;
  * against agent B's independent code up to L = 10¹⁴ (exact agreement);
  * the 64-bit counting near 10¹⁹ against a pure big-integer count;
  * the counterexample recomputed with two different splits of the primes, which gave identical counts.

*What else was found.* For p = 61 and 83 the share is 0.854 and 0.962 at L = 10¹⁹, and still rising. For p = 19 and 23 it appears to converge, as recorded earlier. A second exact counterexample at a smaller prime was found on 13 November: p = 101, L = 10¹⁹ (below). By the same model, the centred windows break (M) for every prime 41 ≤ p ≤ 257 at some L, but not for p = 29, 31 or 37 up to L = 10⁸⁰ (heuristic).

*Consequences.*
* Theorem G remains a correct implication, but its hypothesis is false for p = 101, 113 and 151.
* Theorems H and H′ ((M) for p ≤ 17) are not affected.
* (M₂) and the four-factor case are not affected. Every source in the violating up-set has at least eight prime factors below p, since a 113-smooth number above 2·10¹⁵ has at least eight prime factors.
* The hinge inequality (H_2) is not refuted. Theorem G loses only one term per k, so (H_2) has slack beyond (M).
* For Erdős's question it would be enough to have a *restricted* (M): one for the at most n sources per group (p, j) that come from the set A (with 2n < max A < 8n³). **That is false too (added 13 November 2026; computed; one AI referee pass, referee 17, confirmed it with repairs that are applied here; `restricted_M/NOTES.md`).**
  * The bound max A < 8n³ only limits L from above, so any violating up-set gives a counterexample. Take H + 1 of its sources u, put A = {p·u} ∪ {p·L}, n = H + 2, and let I/p be the centred window.
  * The smallest exact case is a new counterexample to (M) at p = 101, L = 10¹⁹, t = 1212: H = 145,768,280,312 < S = 145,890,520,903, two prime splits agreeing. This gives n ≈ 1.46·10¹¹ and max A ≈ 10²¹.
  * With the weights z_q = log q / log(X + ½) for q < p, z_p = ε → 0 and z = 0 above p, Step 3 of the proof of Theorem G for the group (p, 1) reads εH ≥ εS. So its exact, loss-free form fails too. But for weights in this direction it loses at most about 0.1% of n on this family, because Step 3 needs Hall's condition only averaged over a range of thresholds (referee 17).
  * The share of a group's sources that cannot be placed is 0.08–0.9% where it can be computed exactly (L ≤ 10¹⁹).
  * The saddle-point formula of Hildebrand and Tenenbaum for Ψ reproduces every exact profile to within 10⁻⁴ in E/A, and it predicted the p = 101 case before it was computed.
  * Used beyond 64-bit range, it gives about 15% at n ≈ 3·10²⁰ (p = 113), 54% at n ≈ 10⁷⁰ (p = 1009) and 83% at n ≈ 10²⁸¹ (p = 10007), all inside the allowed range. The referee's lattice-point counts, which use no model, give lower bounds 0.155, 0.540 and 0.823 for these three cases.
  * A heuristic with t ≈ 2p and p → ∞ at fixed α ≥ 1/3 sends the share to 100%. The referee found it sound and outlined a short proof from the Hildebrand–Tenenbaum local estimate; that proof is not written.
  * So per-group injections, i.e. any per-group Hall condition, cannot give (2 + o(1))n, even with a shortfall of o(n) allowed. Per-group *weighted* inequalities with a loss of o(n) are not ruled out; they are the sharpest open target on this route. (H_2) itself is not touched. It has a full unit of slack per element, and for the weights above its left side is 0.

**Theorem G.** Assume (M). Let z_q ∈ [0, 1] for every prime q, w(n) = Σ_q z_q v_q(n) (with multiplicity), M ≥ 1 and I a set of M consecutive positive integers. Then

  Σ_{b ∈ I} (w(b) − 1)⁺ ≥ Σ_{2 ≤ k ≤ M} (w(k) − z_{P⁺(k)} − 1)⁺ ≥ Σ_{k ≤ M} (w(k) − 2)⁺.

That is, (M) implies the hinge inequality (H_2) of Section 1 in full, for every weight and with multiplicity. Only the instances of (M) with z_p > 0 are used.

*Proof.* For real s ≥ 0 and 0 ≤ z ≤ 1 put ℓ(s, z) = (s + z − 1)⁺ − (s − 1)⁺. Then 0 ≤ ℓ(s, z) ≤ z, and ℓ is non-decreasing in s (it is the length of (s, s + z] ∩ (1, ∞)).

*Step 1 (one term for each prime power).* Let n ≥ 1 have the prime factors r₁ ≤ r₂ ≤ … ≤ r_Ω, listed with multiplicity, and σ_i = z_{r_1} + … + z_{r_i}, σ₀ = 0. Then (w(n) − 1)⁺ = Σ_{i=1}^{Ω} ℓ(σ_{i−1}, z_{r_i}), because the sum telescopes and (σ₀ − 1)⁺ = 0. If r_i is the j-th copy of the prime p (1 ≤ j ≤ v_p(n)), then σ_{i−1} = w_{<p}(n) + (j − 1) z_p, where w_{<p}(n) = Σ_{q < p} z_q v_q(n). So

  (w(n) − 1)⁺ = Σ_p Σ_{j=1}^{v_p(n)} ℓ( w_{<p}(n) + (j − 1) z_p, z_p ).

*Step 2 (sum over a set).* For a finite set X of positive integers write X/p^j = {n/p^j : n ∈ X, p^j | n}. Since w_{<p}(n/p^j) = w_{<p}(n), Step 1 gives

  Σ_{n ∈ X} (w(n) − 1)⁺ = Σ_p Σ_{j ≥ 1} Σ_{c ∈ X/p^j} ℓ( w_{<p}(c) + (j − 1) z_p, z_p ).

For X = {1, …, M} the set X/p^j is {1, …, L} with L = ⌊M/p^j⌋. For X = I the set I/p^j consists of at least L consecutive positive integers.

*Step 3 (use of (M)).* Fix p and j with L = ⌊M/p^j⌋ ≥ 1 and z_p > 0, and let J be L consecutive elements of I/p^j. By (M) there is an injection φ from {u ≤ L : P⁺(u) ≥ p} into J with m_p(u) | φ(u). Then v_q(φ(u)) ≥ v_q(u) for every q < p, so w_{<p}(φ(u)) ≥ w_{<p}(u). As ℓ ≥ 0 is non-decreasing in its first argument and φ is injective,

  Σ_{c ∈ I/p^j} ℓ( w_{<p}(c) + (j − 1) z_p, z_p ) ≥ Σ_{u ≤ L, P⁺(u) ≥ p} ℓ( w_{<p}(u) + (j − 1) z_p, z_p ).

(The inequality w_{<p}(φ(u)) ≥ w_{<p}(u) uses z_q ≥ 0.) The terms of I for the pairs (p, j) with p^j > M, which include every prime p > M dividing an element of I, and those with z_p = 0, are ≥ 0 and are dropped.

*Step 4 (what is left out).* Sum Step 3 over all (p, j). The right side is the sum over k ≤ M, k = p^j u, of the terms of Step 1 for k, except those with P⁺(k/p^j) < p. For k ≥ 2 with largest prime factor P and v = v_P(k), a pair (p, j) with p^j | k has P⁺(k/p^j) < p if and only if p = P and j = v: if p < P then P divides k/p^j, if p = P and j < v then P divides k/P^j, and conversely k/P^v has no prime factor ≥ P. (Pairs with z_p = 0 contribute ℓ(·, 0) = 0 on both sides, so they may be included in the sum; if z_P = 0 the term left out is 0.) So exactly one term of k is left out, the last one in the order of Step 1, and what remains is Σ_{i=1}^{Ω−1} ℓ(σ_{i−1}, z_{r_i}) = (σ_{Ω−1} − 1)⁺ = (w(k) − z_P − 1)⁺. Finally z_P ≤ 1. ∎

The term left out for k is exactly min(z_{P⁺(k)}, (w(k) − 1)⁺), so the proof gives a little more: Δ(I) := Σ_{b ∈ I} (w(b) − 1)⁺ − Σ_{k ≤ M} (w(k) − 2)⁺ ≥ Σ_{2 ≤ k ≤ M} [ min(1, (w(k) − 1)⁺) − min(z_{P⁺(k)}, (w(k) − 1)⁺) ] ≥ 0.

**Corollary.** (M) implies g(n) < 2n + π(Y − 1) = (2 + o(1))n, by Theorem G and Corollary 3 of Section 2. So **Erdős's question would be answered by Statement (M).**

**How (M) compares with 9.8.** The squarefree form of (M) (only the primes below p dividing u must divide φ(u)) follows from Conjecture 3 for Q the set of all primes below p, because a number with a prime factor ≥ p lies in X_Q(L). So (M) asks for less than Conjecture 3 in one respect (the numbers it leaves out are all p-smooth numbers, not only those with a simple largest prime factor) and for more in another (prime powers). What is gained: (i) multiplicity is included, which 9.8 could not do; (ii) Theorem G needs no thresholds, levels or weights; (iii) only one set of primes occurs for each p, namely all primes below p (an injection for these serves every subset); (iv) the numbers with the same p-smooth part are interchangeable, so (M) is a transport problem: each window element b chooses one p-smooth divisor χ(b) of b, and every p-smooth m must be chosen at least Φ_p(⌊L/m⌋) − 1 times, where Φ_p(y) is the number of p-rough integers up to y.

**Proposition 9.18 (equivalent forms of (M)).** Fix p. Call a set 𝒰 of p-smooth numbers an *up-set* if it contains every p-smooth multiple of each of its elements. For a set K of integers let Z_p(K) be the number of its p-rough elements, and J/d = {b/d : b ∈ J, d | b}. Statements (a), (b), (c) below are equivalent for each fixed L and J, with (b) and (c) taken over all up-sets. Statement (d) is equivalent to them when all L and J are taken together: for a fixed G, (d) at the pair (a, b) is (b) for L = min(a, b) and J = {max(a, b) + 1, …, a + b}. (For p = 2 everything is trivial.)

 (a) (M) for the prime p, for all L and all windows J of length L.
 (b) For every L, every window J of length L and every up-set 𝒰: #{b ∈ J : m_p(b) ∈ 𝒰} ≥ #{n ≤ L : m_p(n) ∈ 𝒰} − #(𝒰 ∩ [1, L]).
 (c) The same inequality written with rough numbers: Σ_{d ∈ 𝒰} [ Φ_p(⌊L/d⌋) − Z_p(J/d) ] ≤ #(𝒰 ∩ [1, L]). (The bracket is 0 for d > max J and ≤ 0 for d > L, so the sum is finite.)
 (d) For every set G of p-smooth numbers, with 𝓜 the set of all multiples of elements of G and A(t) = #{n ≤ t : n ∈ 𝓜}: A(a + b) ≥ A(a) + A(b) − #{n ≤ min(a, b) : n ∈ 𝓜, n p-smooth} for all integers a, b ≥ 0.

*Proof.* (a) ⟺ (b) is Hall's theorem. A source u can go to b exactly when m_p(u) | b, that is when m_p(u) | m_p(b). The neighbours of a set of sources depend only on the set of their smooth parts, and they are the b with m_p(b) in the up-set 𝒰 generated by these; the largest set of sources with these neighbours consists of all u ≤ L with P⁺(u) ≥ p and m_p(u) ∈ 𝒰, and their number is the right side of (b), since the n ≤ L with m_p(n) ∈ 𝒰 that are not sources are the p-smooth n, for which m_p(n) = n. For an arbitrary up-set 𝒰, every neighbour b of a source u with m_p(u) ∈ 𝒰 has m_p(b) ∈ 𝒰, so the condition of Hall for these sources gives (b) for 𝒰. (b) ⟺ (c): the b ∈ J with m_p(b) = d are d times the p-rough elements of J/d, and the n ≤ L with m_p(n) = d are d times the p-rough numbers up to L/d. (b) ⟺ (d): n is a multiple of an element of the up-set 𝒰 generated by G exactly when m_p(n) ∈ 𝒰, so for J = {a + 1, …, a + b} statement (b) reads A(a + b) − A(a) ≥ A(b) − #{n ≤ b : n ∈ 𝓜, n p-smooth}; exchanging the roles of a and b, which is another instance of (b) (length a, window {b + 1, …, a + b}), gives the same with a in the last term. The number of p-smooth members of 𝓜 up to t does not decrease with t, so the larger of the two lower bounds is the one with min(a, b), and that is (d). The cases a = 0 or b = 0 are trivial, and every up-set is generated by some G. ∎

Form (d) says that the counting function of a set of multiples of p-smooth numbers is superadditive up to the number of its p-smooth members below the shorter length. For G = {all primes below p} it is an upper bound for the number of p-rough integers in an interval: Z_p(J) ≤ Φ_p(L) + Ψ_p(L) − 1, with Ψ_p(L) the number of p-smooth integers up to L. Without the term Ψ_p it would be a statement of Hardy–Littlewood type and false (Section 9.4).

*The shortest way to say (M).* Let G be any finite set of integers ≥ 2 and P the largest prime dividing an element of G. Then (b), for p the next prime after P, reads: **every set of L consecutive positive integers contains at least as many multiples of elements of G as there are multiples n ≤ L of elements of G that have a prime factor larger than P.** (M) is this statement for all G and L. In a window the multiples of each g ∈ G form one arithmetic progression with difference g, whose position is fixed by the window; so (M) is a lower bound for the size of a union of arithmetic progressions with distinct differences, one for each element of G and all its P-friable multiples, and it says that the initial segment is the worst case up to its P-friable members.

**An induction on the prime p, and where it stops.** Let q < p be consecutive primes, so m_p(n) = q^{v_q(n)} m_q(n). Write S_p(L) = {u ≤ L : P⁺(u) ≥ p} for the sources of (M) and W_p(L) for the p-smooth numbers up to L. Consider the following strengthening of (M), for a prime p, a length L and a window J.

**Statement (EX).** There are an injection φ : S_p(L) → J with m_p(u) | φ(u) for every u, and an injection ψ from the set N of those u with m_p(φ(u)) ≠ m_p(u) into W_p(L), such that m_p(φ(u)) | ψ(u) for u ∈ N.

In words: every source lands on a host with exactly its own p-smooth part, except that some sources land on a host with a larger p-smooth part, and each of those is given its own p-smooth number up to L (a *licence*) that is a multiple of the host's p-smooth part.

**Proposition 9.19.** Let q < p be consecutive primes, L ≥ q, and J a window of length L. Suppose (M) holds for the prime q, the length L and the window J, and (EX) holds for the prime p, the length L₁ = ⌊L/q⌋ and some set J₁ of L₁ consecutive elements of J/q (J/q has L₁ or L₁ + 1 elements). Then (M) holds for the prime p, the length L and the window J.

*Proof.* Let φ₀ : S_q(L) → J be the injection for q, and φ₁, ψ₁, N₁ the data of (EX) for L₁, with values in J₁ ⊆ J/q. Sources divisible by q: they are the q·u₁ with u₁ ∈ S_p(L₁); put φ(q u₁) = q φ₁(u₁). Then m_p(q u₁) = q m_p(u₁) divides φ(q u₁). Let O be the set of these hosts. Define θ : O → {1, …, L} by θ(q φ₁(u₁)) = q u₁ if u₁ ∉ N₁ and θ(q φ₁(u₁)) = q ψ₁(u₁) if u₁ ∈ N₁. Both q u₁ and q ψ₁(u₁) are at most q L₁ ≤ L. It is injective (the two kinds of values are q times a source and q times a p-smooth number), its values are multiples of q, hence lie in S_q(L), and

  m_q(h) | m_q(θ(h)) for every h ∈ O:

if u₁ ∉ N₁ then m_p(φ₁(u₁)) = m_p(u₁), so m_q(h) = m_q(u₁) = m_q(q u₁); if u₁ ∈ N₁ then m_p(φ₁(u₁)) divides ψ₁(u₁), so m_q(h) divides m_q(q ψ₁(u₁)).

Sources not divisible by q: let u be one of them; it lies in S_q(L). Put v₀ = u and, as long as φ₀(v_i) ∈ O, v_{i+1} = θ(φ₀(v_i)). The map θ ∘ φ₀ is injective where it is defined and its values are multiples of q, so u is not one of its values, the v_i are distinct, and the sequence ends at some v_k with φ₀(v_k) ∉ O. Put φ(u) = φ₀(v_k). Along the sequence m_q(v_i) | m_q(φ₀(v_i)) | m_q(v_{i+1}), so m_p(u) = m_q(u) divides φ(u) (this is where it is used that q and p are consecutive primes and q ∤ u). The values on sources divisible by q lie in O and are distinct; the values on the other sources lie outside O, and two of them, for sources u and u*, can only agree if the two sequences end at the same element. Going back along the injective map θ ∘ φ₀, the shorter sequence reaches its start, say u, while the other is at some element v*_i of its own sequence; if i > 0 then u is a value of θ ∘ φ₀, a multiple of q, which it is not; so i = 0 and u = u*. ∎

The role of the hypotheses: taking (M) for the smaller prime q on the *same* window gives every multiple of q up to L a host of its own, including the multiples q·w with w p-smooth, which are not sources for p. Those are spare hosts, and a licence ψ₁(u₁) is exactly what tells a displaced number where to go next without losing a prime. This is the first argument in this note in which the bounds from below and from above are not estimated separately.

**Why this is not a proof of (M).** The induction needs (EX) for p at the shorter length, but delivers only (M) for p at the length L. To close it one has to show (EX) at the length L: that the sources not divisible by q that end on a host with a larger p-smooth part can be given licences. I could not: the sequence of a source can end on a multiple of q that φ₁ does not use, and on a host reached through a licence that is already in use. (EX) is true for p = 2, 3, 5 with no licence at all (for p ≤ 5 every window of length ≥ y has at least Φ_p(y) − 1 p-rough elements, so each source finds a host with its own p-smooth part); from p = 7 on that fails (thirteen consecutive integers can contain only two integers coprime to 30, against 7, 11, 13).

**The same statements as inequalities.** Sources with the same p-smooth part are interchangeable, and a host with the right p-smooth part can always be used first (an exchange argument), so (EX) is a transport problem on p-smooth parts. With Hall's theorem it becomes a family of inequalities like (c) of Proposition 9.18; I state the form for the strongest variant, which I call (EX=): the licence of a host b is the number m_p(b) itself, so that the hosts used above their source have distinct p-smooth parts, each at most L.

 (EX=) holds for (p, L, J) if and only if for every up-set 𝒰: Σ_{d ∈ 𝒰, d ≤ L} ( Φ_p(⌊L/d⌋) − Z_p(J/d) )⁺ ≤ #(𝒰 ∩ [1, L]).

So (M) says that the sum of the deficits Φ_p(⌊L/d⌋) − Z_p(J/d) over an up-set is at most the number of its elements up to L, where a surplus at one d may cancel a deficit at another; (EX=) says the same for the positive parts alone. (This equivalence and the exchange argument are not refereed.) (EX=) implies (EX), and (EX) implies (M).

**What the computer says** (`hinge19.py`, `hinge21.py`, and the second session's `check_M/`).

* *(M), every window position.* For every L ≤ 150 and every prime 3 ≤ p ≤ L the maximum assignment was computed for every position of the window modulo the least common multiple of the p-smooth parts that occur (558,114 windows). No shortfall.
* *(M), the referee's own run.* Every window position for p ≤ 41 with L up to between 207 and 520 depending on p (7,839,835 windows), and 15,010 random instances with L ≤ 700: no failure (`referee12/test1b_M_exhaustive.py`).
* *(M), larger windows.* 4,000 windows with L up to 1,500 and 200 windows with L up to 5,000 (random positions, positions just before and at a common multiple of all the smooth parts): no shortfall. The second session tested the simplest case of (b), the bound Z_p(J) ≤ Φ_p(L) + Ψ_p(L) − 1, on windows built by a greedy choice of residues with one round of local improvement, which is the natural place for a failure: no violation at L = 5,000, 20,000 and 100,000, and the excess Z_p(J) − Φ_p(L) stayed at about 3% of Ψ_p(L) or less for moderate p (at L = 100,000: 156 against 12,966 for p = 71, and 872 against 28,862 for p = 211); the smallest slack is always at p = 3. These numbers are as reported by that session (`check_M/sieve_hall.py`, `check_M/sieve_hall_5000_100000.log`); I did not rerun them, and greedy windows are not certified to be the worst.
* *(EX) and (EX=), every window position.* For the 56 pairs (L, p) with L ≤ 26 and p ≥ 5 whose full period (the product of the least powers of the primes below p that exceed L) is at most 3,000,000, every position of the window was tested: 12,675,888 windows, 694,440 of them with at least one source that cannot get a host with its own p-smooth part, at most two such sources in a window. Both (EX) and (EX=) held in every window. (38 further pairs with L ≤ 26 have a longer period and were not run.)
* *(EX) and (EX=), larger windows.* 3,000 windows with L up to 600 for (EX) and 1,500 windows with L up to 500 for (EX=), with random positions and with residues chosen prime power by prime power; up to 27 sources in a window had to go to a host with a larger p-smooth part. No failure.
* *Theorem G.* The second session checked each identity of the proof and the final inequality exactly, for weights that are multiples of 1/D, on random instances (`check_M/check_M.py`); its script also contains a positive control (with the p-smooth numbers added as sources the matching must fail in some windows, and does).

**A second attempt at (M), 11 November 2026 (no proof; recorded so that it is not repeated).**

* *An exact identity.* For consecutive primes q < p, an up-set 𝒰 of p-smooth numbers with slices 𝒰_a = {e q-smooth : q^a e ∈ 𝒰}, windows K_a = J/q^a and lengths L_a = ⌊L/q^a⌋, write D_a(X) = #{c ∈ K_a : m_q(c) ∈ X} − #{u ≤ L_a : P⁺(u) ≥ q, m_q(u) ∈ X}. Then

  #{b ∈ J : m_p(b) ∈ 𝒰} − #{u ≤ L : P⁺(u) ≥ p, m_p(u) ∈ 𝒰} = D₀(𝒰₀) + Σ_{a ≥ 1} D_a(𝒰_a ∖ 𝒰_{a−1}) + #{(a, e) : e ∈ 𝒰_a, q^{a+1} e ≤ L}.

So (M) for p follows, with nothing to spare, from (M) for q and the *band statement* for q: for up-sets 𝒟₀ ⊆ 𝒟₁ of q-smooth numbers and every window K of length ≥ ℓ, #{c ∈ K : m_q(c) ∈ 𝒟₁ ∖ 𝒟₀} ≥ #{u ≤ ℓ : P⁺(u) ≥ q, m_q(u) ∈ 𝒟₁ ∖ 𝒟₀} − #(𝒟₀ ∩ [1, ℓ]). (This is the inequality form of Proposition 9.19; (EX) implies the band statement.)
* *Where it stops.* The same identity applied to a band needs, at each level a, a statement about four up-sets, and that statement is false level by level: an element of J/q^a divisible by a number d larger than L_a is paid for one level down, not at its own level. Every way of splitting the count that I tried (by the largest small prime; by the prime at which a threshold is passed; by the non-multiples of q and the multiples of q separately; one small prime at a time with the allowance shared out by smallest or by largest prime factor) has terms that fail on their own and cancel only in the sum. Splitting off the non-multiples of q repeatedly ends in the false statement that a window has as many p-rough numbers as the initial segment. A counterexample to sharing the allowance prime by prime: G = {6, 10, 14}, L = 20, a window that is odd at its start and divisible by high powers of 3, 5, 7 there has five multiples of G against six in [1, 20].
* *A possible shape for a counterexample, which did not materialise.* Take many moduli m close to L/t. Their progressions have t terms each, and two of them meet at most once. By counting incidences, |ℳ| progressions could in principle cover as few as about t^{3/2}|ℳ|^{1/2} integers, which is below the demand once |ℳ| exceeds about t log² t. But a window fixes only one progression for each modulus, and coincidences in many of the t positions at once need the moduli to form a generalised arithmetic progression of rank about t; moduli of the form D·s with s running over an interval reduce to (M) at a smaller length. I found no such configuration, and the tests agree, but this is where I would look for a failure.
* *Literature, checked on 11 November 2026 (README of Chen's repository only, and one search).* The threshold-2 hinge inequality is still listed there as open (latest entries dated September 2026), with threshold 4 for 0/1 weights; so Theorem E and the reduction to (M) still appear to be new. W. van Doorn, Y. Li and Q. Tang (arXiv:2603.28636) solve Erdős Problem #650: in an interval of length 2·max A one can match only min(m, ⌈2√m⌉) of m integers to distinct multiples in the worst case. That does not contradict (M), in which every source has at least p multiples in the window and the demands are fixed, but it shows how badly matching to distinct multiples can fail for arbitrary sets.

**A third line, 11 November 2026: build the matching greedily (no proof yet, but the first line that produced an explicit construction which never failed).**

Call the sources with p-smooth part m the *class* m; it has c_m = Φ_p(⌊L/m⌋) − 1 members, and they are interchangeable. *Greedy:* take the classes from the largest m to the smallest, and give class m any c_m window elements that are multiples of m and still free. The elements with p-smooth part exactly m are always still free when class m is reached (a larger class cannot divide them), so class m only needs other elements when the window J/m has fewer p-rough elements than [1, L/m].

* *What the computer says* (`hinge23.py`, `hinge24.py`). Three fixed rules for choosing among the free multiples (smallest smooth part first, largest first, fewest extra prime factors first): no failure at any window position for L ≤ 24 (286,560 windows), nor in 1,500 hostile windows with L up to 800, nor for p ≤ 31 with L up to 2,500 (1,400 windows). Adversarial choices (take the elements that the most smaller classes could still use) and random choices: no failure in 1,500 hostile windows with L up to 500, of which 1,126 had a class short of elements with its exact smooth part.
* **Lemma 9.20 (protected hosts).** Let n ≥ 2 be p-smooth with smallest prime factor r₀, and let b = n·j be a window element with m_p(j) ≤ r₀. If a class M > n can use b (that is, M | b), then M = n·s with s | m_p(j). *Proof.* M is p-smooth and divides b, so M | n·m_p(j). Let d = gcd(M, n). Then M/d divides (n/d)·m_p(j) and is coprime to n/d, so M/d divides m_p(j) and M/d ≤ r₀. If d ≠ n, then n/d ≥ r₀ ≥ M/d, so M ≤ n, a contradiction. Hence n | M. ∎
* *Consequence.* When the greedy reaches the class n, at least #{j ∈ J/n : m_p(j) ≤ r₀} − Σ_{1 < s ≤ r₀} c_{ns} multiples of n are free, whatever was chosen before. So the greedy cannot fail at n if

  (P) #{j ∈ K : m_p(j) ≤ r₀} ≥ #{t ≤ ℓ : t not p-smooth, m_p(t) ≤ r₀}  for K = J/n, ℓ = ⌊L/n⌋, r₀ the smallest prime factor of n.

**Proposition 9.21 (not refereed).** If (P) holds for every p-smooth n ≥ 2, then (M) holds for (p, L, J). *Proof.* By Proposition 9.18 it is enough to show D(𝒰) := #{b ∈ J : m_p(b) ∈ 𝒰} − #{u ≤ L : P⁺(u) ≥ p, m_p(u) ∈ 𝒰} ≥ 0 for every up-set 𝒰, by induction on the number of elements of 𝒰 up to max J. If there is none, D(𝒰) = 0; if 1 ∈ 𝒰, then D(𝒰) = Ψ_p(L) ≥ 0. Otherwise let n ≥ 2 be the smallest element of 𝒰, r₀ its smallest prime factor and R = {n s : 1 ≤ s ≤ r₀} ⊆ 𝒰. No element d of 𝒰 outside R divides an element n s of R: d ≥ n, and the argument of Lemma 9.20 (with d in place of M, where d = n is also excluded because n ∈ R) gives d = n s′ with s′ | s. So 𝒰 ∖ R is an up-set with fewer elements, and D(𝒰) = D(𝒰 ∖ R) + [#{j ∈ J/n : m_p(j) ≤ r₀} − #{t ≤ ⌊L/n⌋ : t not p-smooth, m_p(t) ≤ r₀}], where the bracket is ≥ 0 by (P). ∎

*How often (P) holds* (`hinge26.py`). At every window position for L ≤ 40 and 7 ≤ p ≤ L/2 (2,052,000 windows): (P) holds for every class, so there (M) follows from Proposition 9.21 and the greedy needs protected hosts only. In 2,500 random and hostile windows with L up to 1,200, (P) failed for some class in 536, by up to 21; the smallest failing case found is L = 93, p = 11, the class n = 2, short by one. In all of these the greedy still succeeded by taking other free multiples. **So "protected hosts are always enough" is false, and "protected hosts first, then any free multiple, never gets stuck" is true in every test but not proved**: once a class has to leave its protected hosts, it competes with the classes n·u/v of the next item, and bounding that competition is the whole matching problem again.

**Proposition 9.22 (a second protection; not refereed).** For a prime q₀ < p let Φ_{q₀}(y) be the number of q₀-rough integers up to y, Z_{q₀}(K) the number of q₀-rough elements of K, and A_{q₀,p}(y) the number of integers in [1, y] all of whose prime factors lie in [q₀, p) (1 is counted). Suppose that for every p-smooth n ≥ 2, with q₀ the largest prime factor of n, ℓ = ⌊L/n⌋ and K = J/n,

  (R)  Φ_{q₀}(ℓ) − Z_{q₀}(K) ≤ A_{q₀,p}(ℓ).

Then (M) holds for (p, L, J).

*Proof.* As in Proposition 9.21 we show D(𝒰) ≥ 0 for every up-set 𝒰 by induction on the number of its elements up to max J. Elements of 𝒰 above max J carry neither window elements nor sources, so we may assume that 𝒰 is generated by numbers ≤ max J; and the cases 𝒰 = ∅ and 1 ∈ 𝒰 are as before. Order the p-smooth numbers by comparing their exponents at 2, then at 3, then at 5, and so on (the smaller exponent at the first prime where they differ comes first). This is a well-order, it is compatible with multiplication, and a proper divisor comes before its multiple. Let n be the first element of 𝒰 in this order; it is a generator, so n ≤ max J. Let q₀ = P⁺(n), let 𝒞 be the set of p-smooth s all of whose prime factors are ≥ q₀, and R = {n s : s ∈ 𝒞}.

*No element d of 𝒰 outside R divides an element n s of R.* Put g = gcd(d, n), u = d/g, v = n/g; then gcd(u, v) = 1 and u | s. If v = 1 then d = n u ∈ R. Let v > 1. If u = 1 then d is a proper divisor of n and comes before n, which is impossible. Otherwise every prime factor of u is ≥ q₀ and every prime factor of v is ≤ q₀, and they have no prime in common, so the smallest prime dividing uv divides v; hence u comes before v, so d = g u comes before n = g v, which is again impossible.

So 𝒰 ∖ R is an up-set with fewer elements up to max J, and D(𝒰) = D(𝒰 ∖ R) + [Z_{q₀}(J/n) − (Φ_{q₀}(ℓ) − A_{q₀,p}(ℓ))]: the elements n j of J with m_p(j) ∈ 𝒞 are those with j q₀-rough, and the sources n t with m_p(t) ∈ 𝒞 are those with t ≤ ℓ q₀-rough and not p-smooth. The bracket is ≥ 0 by (R). ∎

**Theorem H (unconditional; not refereed).** Statement (M) holds for every prime p ≤ 11, every L and every window. Consequently, by Theorem G, **the hinge inequality with threshold 2 holds, with multiplicity, for every weight that is zero on the primes above 11**: Σ_{k ≤ M} (w(k) − 2)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺ whenever w = Σ_{q ≤ 11} z_q v_q with 0 ≤ z_q ≤ 1. (Correction of 12 November 2026: this is not the first such case. Chen's repository, version 14 of September 2026, already proves (H_2) for weights supported on at most four primes and for several five-prime configurations, as found by the literature search in `attackD_lit/NOTES.md`. Theorem H′ goes further in one direction: it covers every weight on the seven primes up to 17. Ziming Wang's work of 21 October 2026 (see Section 2) states a related bound of a different kind: when the sources use at most five primes in total, the fractional cost is at most 2n and the integer cost at most 2n + 4. That is a bound on the cost of covering, not (H_2) itself, and it neither contains nor is contained in Theorem H′.)

*Proof.* The left side of (R) is at most D_{q₀}(ℓ) := Φ_{q₀}(ℓ) − (the least number of q₀-rough integers among ℓ consecutive integers), which depends only on ℓ modulo the product of the primes below q₀. For q₀ = 2 it is 0. For q₀ = 3 and 5 it is at most 1, and A ≥ 1. For q₀ = 7 (integers coprime to 30) it is at most 2, and it is 2 only for ℓ ≡ 13, 17, 19, 20, 21, 23 (mod 30), so only for ℓ ≥ 13, where A_{7,p}(ℓ) ≥ 2 because 1 and 7 are counted. These values were computed for every ℓ and every window position (`hinge28.py`). A p-smooth n with p ≤ 11 has q₀ ≤ 7, so Proposition 9.22 applies. ∎

*How far (R) reaches* (`hinge28.py`, log `hinge28.log`; exact, every ℓ and every window position modulo the period). (R) holds for q₀ ≤ 7 and every p; for q₀ = 11 and every p ≥ 17; for q₀ = 13 and every p ≥ 31. It fails when q₀ is the largest prime below p or close to it: for (q₀, p) = (11, 13) first at ℓ = 19 (deficit 3, allowance 2), for (13, 17) at ℓ = 19, for (17, 19) at ℓ = 19, and in every failing pair the first failure is by exactly one. So for p ≥ 13 Proposition 9.22 alone does not give (M): the up-sets whose first element has a largest prime factor close to p need a further argument, and they miss by one. Proposition 9.21 (order by size) and Proposition 9.22 (order by exponents from the smallest prime) are two instances of one scheme: choose an element n of 𝒰 and a divisor-closed set of cofactors that no other element of 𝒰 can divide into.

*The exact formula behind Proposition 9.22 (a tree; checked numerically on 400 random cases, not refereed).* Make the p-smooth numbers into a tree: the parent of n ≥ 2 is n/P⁺(n), so the children of n are the n·r with r a prime, P⁺(n) ≤ r < p, and the descendants of n are the n·s with every prime factor of s at least P⁺(n). An up-set 𝒰 contains all descendants of each of its elements, so it is the disjoint union of the subtrees below its *cores*, the elements of 𝒰 whose parent is not in 𝒰. Hence, exactly,

  D(𝒰) = Σ_{n core of 𝒰} τ(n),  τ(n) = Z_{q₀}(J/n) − Φ_{q₀}(⌊L/n⌋) + A_{q₀,p}(⌊L/n⌋),  q₀ = P⁺(n).

(M) is the statement that this sum is never negative. (R) is the statement that every single τ(n) is non-negative, which is true when P⁺(n) ≤ 7 and false when P⁺(n) is close to p. The cores of an up-set are not arbitrary: if n is a core then every multiple of n lies in 𝒰, and the cores of the principal up-set of n are exactly the n·s with all prime factors of s below P⁺(n), whose τ add up to Ψ_p(⌊L/n⌋) plus 0 or 1. A proof of (M) for p ≥ 13 has to show that a core with negative τ always comes with enough cores of positive τ. For p = 13 the only negative values are τ(n) = −1, for P⁺(n) = 11 and 19 ≤ ⌊L/n⌋ ≤ 120.

*A stronger statement suggested by the tests* (`hinge27.py`). Call a multiple of a generator g *private* if no other generator divides it. In 1,521 families of generators chosen at random and then changed step by step to make things worse (L ≤ 400), some generator always had at least as many private multiples in the window as it has private multiples up to L that are not p-smooth, with a margin of at least 3; in 1,673 random families (L ≤ 600) every generator had this property. If some generator always has it, (M) follows by removing the private multiples of that generator and repeating. Every generator having it is false in general (take the generators that make (R) fail).

(P) is a lower bound for the number of window elements whose p-smooth part is at most r₀. For r₀ = 1 it would be the false statement that a window has as many p-rough numbers as [1, ℓ]; for r₀ ≥ 2 it can also fail (a window of length ≥ p in which every element is divisible by 4 or by an odd prime below p), so (P) is not the whole answer.
* *A careless greedy can fail in principle.* The classes larger than n that can use a multiple n·j are exactly the n·s with s | j and the n·u/v with v | n, 1 < v < u, gcd(u, v) = 1, u | j. If n is divisible by every v up to about L/n, the largest number of multiples of n that these classes can take is a maximum flow that depends only on K = J/n (`hinge25.py`). In 47 of 550 hostile windows K (p ≤ 80, ℓ ≤ 3p) that number left fewer than c_n multiples of n. This needs L of the size of n·ℓ with n divisible by all numbers up to ℓ, far beyond the tests above, and it does not contradict (M): the other classes have many hosts that are not multiples of n. It does show that a proof by greedy needs a rule for the choice, for example *protected hosts first*, and an argument that the classes n·u/v are then never forced onto multiples of n.
* *The same in the language of Hall's condition (an exact formula, not refereed).* Let 𝒰 be the up-set generated by g₁ < g₂ < … < g_k and write E_K(s) = Z_p(K/s) − (Φ_p(⌊ℓ/s⌋) − 1) for a window K of length ≥ ℓ (elements of K with p-smooth part exactly s, minus the sources up to ℓ with that p-smooth part). Splitting 𝒰 into the pieces ↑g_i ∖ ↑{g_{i+1}, …, g_k} gives

  #{b ∈ J : m_p(b) ∈ 𝒰} − #{u ≤ L : P⁺(u) ≥ p, m_p(u) ∈ 𝒰} = Σ_{i=1}^{k} Σ_{s ∈ 𝒞_i} E_{J/g_i}(s),  𝒞_i = {s p-smooth : g_i s is not a multiple of any g_j with j > i}.

Each 𝒞_i is closed under taking divisors, the last one is the set of all p-smooth numbers (its term is Ψ_p(⌊L/g_k⌋) plus 0 or 1), and by Lemma 9.20 every 𝒞_i contains all s up to the smallest prime factor of g_i. (M) says that the sum is never negative. A term can be negative on its own, when the window J/g_i is poor in elements with small p-smooth part; then (P) fails for it, and the proof has to find the compensation in the terms of the larger generators. This is the precise form of what is still missing.
* *A normal form for windows (classical, used by Erdős for products of consecutive integers).* For each prime r < p let b_r be an element of J with the largest r-adic valuation. Then v_r(b) = v_r(b − b_r) for every other b ∈ J, and 0 < |b − b_r| < L. So, for the primes below p, a window of length L is described completely by the positions c_r of these *centres*: the element at position i has r-adic valuation v_r(i − c_r). The initial segment is the case in which all centres sit at 0; if all centres coincide, the window is two initial segments glued at one element. In particular, after removing one element for each prime, the window has at most ⌊(L − 1)/r^a⌋ multiples of each prime power r^a: the surplus of a window over [1, L] sits on at most π(p − 1) elements.

**Referee** (referee 12, 11 November 2026; report in `referee12/REPORT.md`, with its own scripts and logs in `referee12`). The referee was given the text of Theorem G, Proposition 9.18 and Proposition 9.19 with their proofs, without the test results, was told to assume a hidden mistake in each proof, and read nothing else. Verdict: "All three proofs hold. I looked for a hidden mistake in each and found none, by hand or by computer." It asked for repairs of wording and of quantifiers (the converse in Step 4 of Theorem G; the case z_p = 0; which of the equivalences of Proposition 9.18 hold for fixed L and J; the condition of Hall for arbitrary up-sets; three clarifications in Proposition 9.19); all are made above. Its computations, with its own code: every identity in the proof of Theorem G on 175,533 weighted instances; 430,430 maximum matchings for Step 3, with a negative control; the equivalences of Proposition 9.18 in 164,125 cases, including artificially enlarged source sets so that both truth values occur; and 240,734 constructions of φ exactly as in the proof of Proposition 9.19, with controls that break when the sequences, the licences or the consecutiveness of the primes are removed. Not checked by it: Statement (M) and (EX) beyond its own ranges (neither is proved), and anything outside the text it was given.

**A fourth line, 11 November 2026 (later): the primes in another order. Result: (M) for p = 13 and p = 17.**

*Status: Proposition 9.23 and Theorem H′ are not refereed. Proposition 9.23 is the proof of Proposition 9.22 with the order of the primes changed; the computation behind Theorem H′ is exact and was done by two independent methods that agree. The part on p = 19 is supported by computation only.*

**Proposition 9.23 (Proposition 9.22 with the primes in any order; not refereed).** Let p be a prime and π₁, …, π_k the primes below p in some order; put S_i = {π₁, …, π_{i−1}} (so S₁ = ∅). Call an integer *free of S* if it has no prime factor in S. For a set S of primes below p consider

  (R_S) for every ℓ ≥ 1 and every set K of ℓ consecutive integers, #{j ∈ K : j free of S} ≥ #{t ≤ ℓ : t free of S, t not p-smooth}.

If (R_S) holds for S = S₁, S₂, …, S_k, then (M) holds for p, for every L and every window J.

*Proof.* The proof of Proposition 9.22, with the exponents read in the order π: compare p-smooth numbers by their exponent at π₁, then at π₂, and so on (the smaller exponent at the first prime where they differ comes first). This is a well-order, compatible with multiplication, and a proper divisor comes before its multiple. As there, we may assume that 𝒰 is generated by numbers ≤ max J and that 1 ∉ 𝒰. Let n be the first element of 𝒰; it is a generator, so n ≤ max J. Let q₀ = π_i be the prime factor of n that comes last in π, 𝒞 the set of p-smooth s all of whose prime factors are among π_i, …, π_k, and R = n𝒞. Suppose d ∈ 𝒰 ∖ R divides n s with s ∈ 𝒞, and put g = gcd(d, n), u = d/g, v = n/g, so gcd(u, v) = 1 and u | s. If v = 1 then d = n u ∈ R. If u = 1 and v > 1, d is a proper divisor of n and comes before n. If u, v > 1: the prime factors of u come at or after q₀ in π (as u | s), those of v at or before q₀ (as v | n), and they are different primes; so the prime of uv that comes first in π divides v, and d = g u comes before n = g v. Both contradict the choice of n. Hence 𝒰 ∖ R is an up-set with fewer elements up to max J, and D(𝒰) = D(𝒰 ∖ R) + [#{j ∈ J/n : j free of S_i} − #{t ≤ ⌊L/n⌋ : t free of S_i, t not p-smooth}]: an element n j of J has p-smooth part in R exactly when j is free of S_i, and a source n t has p-smooth part in R exactly when t ≤ ⌊L/n⌋ is free of S_i (and t is not p-smooth, because u = n t is a source). J/n contains ⌊L/n⌋ consecutive integers, so the bracket is ≥ 0 by (R_{S_i}). Induction on the number of elements up to max J. ∎

For the increasing order, S_i is the set of primes below q₀ = π_i, and (R_S) is condition (R) of Proposition 9.22: the t ≤ ℓ free of S are counted by Φ_{q₀}(ℓ), and the p-smooth ones among them by A_{q₀,p}(ℓ).

*Computing (R_S) exactly.* Write (R_S) as Φ_S(ℓ) − Zmin_S(ℓ) ≤ A_T(ℓ), where Φ_S(ℓ) is the number of t ≤ ℓ free of S, Zmin_S(ℓ) the least number of integers free of S among ℓ consecutive integers, and A_T(ℓ) the number of t ≤ ℓ all of whose prime factors lie in T = {primes below p} ∖ S (1 counted). The left side is periodic in ℓ with period ∏S (one more full period adds φ(∏S) to both of its terms) and A_T does not decrease, so it suffices to check ℓ < ∏S. To compute Zmin: let s₀ < s₁ < … be the integers free of S and G_c = max_i (s_{i+c} − s_i). A window with the fewest such integers can be taken to start just after some s_i, so every window of length ℓ contains at least c of them if and only if G_c ≤ ℓ. With x_c the c-th smallest integer that is free of S and not p-smooth, (R_S) is the statement G_c ≤ x_c for every c with x_c < ∏S (`hinge29.py`). `hinge30.py chain` checks the same sets in a second way, by taking for every ℓ < ∏S the minimum over every window position directly; the two agree on every set below.

**Theorem H′ (unconditional; not refereed).** Statement (M) holds for p = 13 and for p = 17. With Theorem H, (M) holds for every prime p ≤ 17, and by Theorem G **the hinge inequality with threshold 2 holds, with multiplicity, for every weight that is zero on the primes above 17.**

*Proof.* Proposition 9.23 with the primes in decreasing order: (11, 7, 5, 3, 2) for p = 13 and (13, 11, 7, 5, 3, 2) for p = 17. The sets S that occur are {11}, {7, 11}, {5, 7, 11}, {3, 5, 7, 11} for p = 13 and {13}, {11, 13}, {7, 11, 13}, {5, 7, 11, 13}, {3, 5, 7, 11, 13} for p = 17, with products at most 15,015. (R_S) holds for each of them at every ℓ below the product, by both computations. ∎

*Why the order matters.* In the increasing order the last step sieves by 2, 3, 5, 7 and its allowance is only the powers of 11; a window of 19 integers containing only two integers prime to 210 already beats it. In the decreasing order the last step sieves by the odd primes and its allowance is the powers of 2, which grow faster. A search over all orders (`hinge29.py 17 13`) shows that for p = 13 the last set S must be {2, 5, 7, 11} or {3, 5, 7, 11}, and for p = 17 it must be {3, 5, 7, 11, 13}; every other set of all primes but one fails.

*Tests of the proof itself* (`hinge30.py`). The peeling of Proposition 9.23 in decreasing order was carried out step by step in 1,500 random windows and up-sets (p = 13 and 17, L ≤ 400): in every step no other element of 𝒰 divided an element of the block, the contribution of the block agreed with the formula, the contributions added up to D(𝒰), and none was negative. Control: in 15 windows built so that J/(11m) is a worst window for 210 at length 19, the increasing order produced a negative block every time and the decreasing order never; in 72 windows built to be worst for the decreasing order's own sets, no block was negative.

**p = 19: no order works.** Every set of six of the seven primes below 19 fails (R_S) (`hinge29.py 19 19`, log `hinge29_p19.log`; shortfalls in `hinge29_p19_shortfall.log`, which lists for each ℓ below the period by how many integers the window falls short). The set that leaves out 2 (the last set of the decreasing order) fails only for 102 lengths, all between ℓ = 173 and ℓ = 779, by 1 (70 lengths), 2 (28) or 3 (4); for ℓ above the period the allowance is larger and it does not fail. Leaving out 3 fails first at ℓ = 73 (323 lengths, by up to 5), leaving out 5 or 7 at ℓ = 31, leaving out 11, 13 or 17 at ℓ = 19 (thousands of lengths each, by up to 7). The last set of every order leaves out exactly one prime, so Proposition 9.23 cannot give (M) for p = 19. In decreasing order the only negative blocks are those of an even first element n with ⌊L/n⌋ one of those 102 lengths, and each is short by at most 3.

*Orders cannot finish the problem.* For an order whose last prime is 2, the last step needs at least that every p consecutive integers contain one free of the odd primes below p (the smallest x_c is p itself). Since j(2m) = 2j(m) for odd m, where j is Jacobsthal's function (the odd elements of a run of integers sharing a factor with 2m, divided by 2 modulo m, form a run for m, and conversely), this says j(∏_{q<p} q) ≤ 2p. Jacobsthal's function of the primorial grows faster than any constant times p (Rankin; Ford, Green, Konyagin, Maynard and Tao; not re-checked here), so this fails for every large p. I expect the same for every other last prime, but have not proved it. So reordering moves the frontier from 11 to 17 and no further on its own.

**A reduction for p = 19 that survives every test: two primes at a time (statement (N_{S,T}); not proved).** Split the primes below p into two sets S and T, and call a number a *T-number* if all its prime factors lie in T. Group the elements of an up-set 𝒰 by their S-part: those with S-part μ are μ·W_μ, where W_μ = {w a T-number : μ w ∈ 𝒰} is an up-set of T-numbers. Exactly as in the proof of Proposition 9.23 (an element μ j of J has its p-smooth part in μ W_μ exactly when j is free of S and the T-part m_T(j) lies in W_μ), this gives the identity

  D(𝒰) = Σ_μ N_μ,  N_μ = #{j ∈ J/μ : j free of S, m_T(j) ∈ W_μ} − #{t ≤ ⌊L/μ⌋ : t free of S, t not p-smooth, m_T(t) ∈ W_μ}.

So (M) for p follows from

  (N_{S,T}) for every up-set W of T-numbers, every ℓ and every set K of ℓ consecutive integers, #{j ∈ K : j free of S, m_T(j) ∈ W} ≥ #{t ≤ ℓ : t free of S, t not p-smooth, m_T(t) ∈ W}.

For T = all primes below p this is (M) itself; for one prime T = {r} it is (R_S); for W the multiples of a single T-number w it is (R_S) at the window K/w. Proposition 9.23 proves (N_{S,T}) by taking the primes of T one at a time, which needs (R) for the sets S ∪ {first primes of T}. For two primes, T = {r, s}, W is a staircase in the plane of the exponents of r and s, and for a fixed window the smallest value of the difference over all staircases is a short dynamic programme over rows (`hinge31.py`). For p = 19, S the other five primes and T = {2, 3}, {2, 5}, {3, 5} or {2, 7}, 3,900 windows were tested (random ones, and windows built so that K/(r^a s^c) is a worst window for S ∪ {r} or S ∪ {s} at a failing length): the difference was never negative over any staircase. In 1,452 of these windows a single row or column of some staircase was negative, so that the step-by-step peeling of Proposition 9.23 fails there for one of the two orders of r and s; in 145 windows it fails for both. In every case (R_S) holds for the five primes S themselves, so every quadrant is non-negative, and the negative rows are always absorbed by other rows of the same staircase. **A proof of (N_{S,T}) for S = {5, 7, 11, 13, 17} and T = {2, 3} would give (M) for p = 19.** It is a statement about two primes only, in a universe sieved by S, and with the rows peeled from the bottom its only negative pieces are rows whose window has one of the 102 lengths between 173 and 779 above, each short by at most 3; but I do not have a proof.

**What is missing.** A proof of (M) for every prime p ≥ 19 (it is now proved for p ≤ 17, Theorems H and H′, not refereed). After Theorem G and Theorem R nothing else stands between this note and g(n) ≤ (2 + o(1))n. Ways to attack it that are not exhausted: (i) prove (EX) or (EX=) at the length L in the setting of Proposition 9.19, for instance by choosing φ₀ and φ₁ so that the sequences avoid the unused multiples of q; (ii) prove the inequality (EX=) directly by induction on p, using Φ_p(y) = Φ_q(y) − Φ_q(y/q) and Z_p(K) = Z_q(K) − Z_q(K/q): for a fixed q-smooth e the deficits at e, qe, q²e, … are the successive differences of the deficits x_a = Φ_q(⌊L/(q^a e)⌋) − Z_q(J/(q^a e)), and what is needed is a bound for the total descent of this sequence, of which the induction hypothesis controls only the positive parts x_a⁺; (iii) form (d) of Proposition 9.18, which is symmetric in the two lengths. The exact bound g(n) ≤ 2n is a different matter (Section 6).

### 9.10 Elements with at most three prime factors (Lemma 9.24 and Proposition 9.25)

*Added 12 November 2026. Status: one independent AI referee pass (referee 16; report in `referee16/REPORT.md`, with its own scripts and logs in `referee16`). It found no error in Lemma 9.24 or in Proposition 9.25, and it found that the cited results below match this note. Its wording repairs are applied here. An earlier pass (referee 15) was stopped before it gave a verdict; the tests it ran found no failure. No human has read this section. In the working files (`lpscan/NOTES.md`, `HANDOFF.md`) Lemma 9.24 is called Lemma H and Proposition 9.25 is called Proposition T.*

Proposition 9.25 answers Erdős's question in the form g(A, x) ≤ 2n + O(n / log n) for every set A whose smooth elements have at most three prime factors. It assumes no unproved statement: it proves directly the one instance of the hinge inequality that the proof of Theorem R uses.

*Related work (added 17 November 2026).* Two earlier results also give 2n-type bounds for restricted sets A, under a different kind of restriction. Chen's repository (version 14, September 2026) proves (H_2) for weights supported on at most four primes and for several five-prime configurations. Ziming Wang's work of 21 October 2026 (see Section 2) states that when the sources use at most five primes in total, the fractional cost is at most 2n and the integer cost at most 2n + 4. Both restrict the number of distinct primes involved. Proposition 9.25 instead restricts the number of prime factors of each smooth element and allows any number of primes overall. Neither kind of restriction contains the other.

**Notation.** Ω(a) is the number of prime factors of a, counted with multiplicity, and P⁺(a) is its largest prime factor. A *weight* is w = Σ_q z_q v_q with 0 ≤ z_q ≤ 1 for every prime q, where v_q is the q-adic valuation. For a prime p, w_{<p} = Σ_{q<p} z_q v_q. For s ≥ 0 and 0 ≤ z ≤ 1, ℓ(s, z) = (s + z − 1)⁺ − (s − 1)⁺, as in 9.9. For a finite set K of integers and d ≥ 1, K/d = {b/d : b ∈ K, d | b}. If K consists of L consecutive positive integers, then K/d is a set of consecutive positive integers with at least ⌊L/d⌋ elements. For a set Q of primes, z₀(ℓ; Q) is the number of u ≤ ℓ divisible by no prime of Q (with z₀(0; Q) = 0), and Z(K; Q) is the number of elements of K divisible by no prime of Q. Finally, Q_{<a} = {r ∈ Q : r < a}.

**What is used from earlier sections.**

**[C1]** (proof of Theorem R, Section 3, with c = 2). Let Y ≥ 3 be an integer with Y − π(Y − 1) ≥ 2n, and let S = {a ∈ A : P⁺(a) < Y}. The proof of Theorem R uses the hinge inequality only once, in the step "Value", for one weight w supported on the primes dividing ∏S, in the form Σ_{a ∈ S} w(a) ≤ 2|S| + Σ_{b ∈ I} (w(b) − 1)⁺. Everything else in that proof is unconditional and gives g(A, x) < 2n + π(Y − 1).

**[C2]** (Steps 1 and 2 of the proof of Theorem G, Section 9.9. These two steps are identities and do not use Statement (M); only Step 3 does). For every weight w and every finite set X of positive integers,

 Σ_{n ∈ X} (w(n) − 1)⁺ = Σ_p Σ_{j ≥ 1} Σ_{c ∈ X/p^j} ℓ( w_{<p}(c) + (j − 1) z_p, z_p ).

In detail: let n have the prime factors r₁ ≤ … ≤ r_Ω (with multiplicity) and put σ_i = z_{r₁} + … + z_{r_i}. Then (w(n) − 1)⁺ = Σ_i ℓ(σ_{i−1}, z_{r_i}). If r_i is the j-th copy of the prime p, then σ_{i−1} = w_{<p}(n) + (j − 1) z_p = w_{<p}(n/p^j) + (j − 1) z_p. Also 0 ≤ ℓ(s, z) ≤ z, and ℓ is non-decreasing in s.

**[C3]** (Lemma 9.8 in Section 9.6 together with Theorem D in Section 9.7; the sentence "In words" after Theorem D). For every finite set Q of primes, every ℓ ≥ 1 and every set K of ℓ consecutive positive integers, Z(K; Q) ≥ z₀(ℓ; Q) − |Q| − Λ(ℓ; Q). Here Λ ≥ 0 is the loss defined by the recursion in Section 9.7.

**[C4]** (Lemma 9.12). Λ(ℓ; Q) ≤ U(ℓ; Q) := Σ_D m_D. The sum runs over the sets D ⊆ Q with |D| even, |D| ≥ 2 and ∏D ≤ ℓ. For each such D, r_D = min D, L_D = ⌊ℓ/∏D⌋ and m_D = min( |Q_{<r_D}|, z₀(L_D; Q_{<r_D}) ).

**[C5]** (proof of Lemma 9.13). For D as in [C4], let V(D) = {u ≤ L_D : every prime factor of u is smaller than r_D, and at most one prime of Q divides u}, with elements v₁ < v₂ < …. Then |V(D)| ≥ m_D. The map (D, i) ↦ ∏D · v_i (1 ≤ i ≤ m_D) is injective, and all its values are ≤ ℓ.

**Lemma 9.24 (Lemma H).** Let p be a prime, H a set of primes below p, L ≥ 1 and J a set of L consecutive positive integers. Then

 #{c ∈ J : some prime of H divides c} ≥ #{u ≤ L : some prime of H divides u, and u has a prime factor ≥ p}.

*Proof.* For a ∈ H put Q_a = H_{<a}, n_a = |Q_a| and ℓ_a = ⌊L/a⌋.

*Step 1.* Sort the elements of J that are divisible by a prime of H by the smallest such prime a. Those with smallest prime a are the numbers a·j with j ∈ J/a divisible by no prime of Q_a. So #{c ∈ J : some prime of H divides c} = Σ_{a ∈ H} Z(J/a; Q_a). In the same way, #{u ≤ L : some prime of H divides u} = Σ_{a ∈ H} z₀(ℓ_a; Q_a).

*Step 2.* If ℓ_a ≥ 1, then J/a contains a set K of ℓ_a consecutive positive integers, so by [C3] Z(J/a; Q_a) ≥ Z(K; Q_a) ≥ z₀(ℓ_a; Q_a) − n_a − Λ(ℓ_a; Q_a). Also Z ≥ 0. Put m_a = min( z₀(ℓ_a; Q_a), n_a + Λ(ℓ_a; Q_a) ), and m_a = 0 when ℓ_a = 0. Then

 Z(J/a; Q_a) ≥ z₀(ℓ_a; Q_a) − m_a.

*Step 3.* Claim: Σ_{a ∈ H} m_a ≤ #{k ≤ L : P⁺(k) ∈ H}.
Let a ∈ H with ℓ_a ≥ 1, and write Q = Q_a and ℓ = ℓ_a. For γ ≥ 0, min(α, β + γ) ≤ min(α, β) + γ. Apply this with γ = Λ(ℓ; Q), which is ≥ 0, and then use [C4]: m_a ≤ min(z₀(ℓ; Q), n_a) + U(ℓ; Q). We now give min(z₀(ℓ; Q), n_a) + U(ℓ; Q) distinct integers k ≤ L with P⁺(k) = a.
 (i) Let V_a = {v ≤ ℓ : every prime factor of v is smaller than a, and at most one prime of H divides v}. It has at least min(z₀(ℓ; Q), n_a) elements. If ℓ < a, every v ≤ ℓ has all its prime factors below a, and those v divisible by no prime of Q are divisible by no prime of H; so V_a contains all z₀(ℓ; Q) of them. If ℓ ≥ a, V_a contains 1 and the n_a primes of Q. Take the numbers a·v for the first min(z₀(ℓ; Q), n_a) elements v of V_a.
 (ii) Take the sets D of [C4] for the pair (ℓ_a, Q_a). L_D, m_D and V(D) are also taken for this pair, so "at most one prime of Q divides u" refers to Q = Q_a. For each such D and each 1 ≤ i ≤ m_D, take a·∏D·v_i, with v_i as in [C5].
 All these numbers are ≤ a·ℓ ≤ L. Apart from the single factor a, their prime factors are smaller than a: the primes of D lie in Q = H_{<a}, and the prime factors of v are smaller than a (in (i)) or than min D (in (ii)). So P⁺(k) = a. Hence a = P⁺(k) is determined by k, and for a fixed a, k ↦ k/a is injective. In (i), at most one prime of H divides k/a. In (ii), the at least two primes of D ⊆ H divide k/a. So the two kinds are told apart by the number of primes of H that divide k/a. The numbers of kind (i) are distinct because the v are distinct, and those of kind (ii) are distinct by [C5]. Numbers belonging to different a have different largest prime factors. This proves the claim.

*Step 4.* By Steps 1 to 3,
 #{c ∈ J : some prime of H divides c} ≥ #{u ≤ L : some prime of H divides u} − #{k ≤ L : P⁺(k) ∈ H}.
Every k with P⁺(k) ∈ H is divisible by a prime of H and has no prime factor ≥ p. So the right side is at least the number of u ≤ L that are divisible by a prime of H and have a prime factor ≥ p. ∎

**Proposition 9.25 (Proposition T).** Let Y ≥ 3 be an integer with Y − π(Y − 1) ≥ 2n. Suppose every a ∈ A with P⁺(a) < Y has Ω(a) ≤ 3. Then g(A, x) < 2n + π(Y − 1) for every x. In particular, g(A, x) ≤ 2n + O(n / log n) for every set A of n integers ≥ 2 each of which has at most three prime factors counted with multiplicity (Ω(a) ≤ 3).

(Read with distinct prime factors the last sentence would be a different claim, which the proof does not cover: 2⁵·3 has two distinct prime factors but Ω = 6.)

*Proof.* Let S = {a ∈ A : P⁺(a) < Y}. Since w(a) ≤ 2 + (w(a) − 2)⁺, by [C1] it is enough to prove, for every weight w,

 (∗) Σ_{a ∈ S} (w(a) − 2)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺.

By [C2] with X = I, the right side is Σ_p Σ_{j ≥ 1} Σ_{c ∈ I/p^j} ℓ(w_{<p}(c) + (j − 1) z_p, z_p). This is a sum of non-negative terms, with one inner sum for each pair (p, j).

Let a ∈ S. If Ω(a) ≤ 2, then w(a) ≤ 2. Otherwise let a = r₁ r₂ r₃ with primes r₁ ≤ r₂ ≤ r₃. Since z_{r₃} ≤ 1, (w(a) − 2)⁺ ≤ (z_{r₁} + z_{r₂} − 1)⁺ = ℓ(z_{r₁}, z_{r₂}). Put p = r₂.

*Case A: r₁ = r₂ = p.* The term is ℓ(z_p, z_p), and u = a/p² = r₃ ≤ ⌊M/p²⌋. Different a of this case with the same p give different u, so there are at most ⌊M/p²⌋ of them. Every c ∈ I/p² has ℓ(w_{<p}(c) + z_p, z_p) ≥ ℓ(z_p, z_p), and I/p² has at least ⌊M/p²⌋ elements. So the inner sum of the pair (p, 2) is at least the sum of the terms of the elements of Case A with this p.

*Case B: r₁ < r₂ = p.* The term is ℓ(z_{r₁}, z_p). Put u = a/p = r₁ r₃ ≤ L := ⌊M/p⌋. Then r₃ ≥ p and w_{<p}(u) = z_{r₁}. Different a of this case with the same p give different u. If L = 0 there is nothing to prove. Otherwise fix a set J of L consecutive elements of I/p. For 0 ≤ z ≤ 1 and s ≥ 0, ℓ(s, z) is the measure of the set of θ ∈ [1 − z, 1) with θ < s. Fix θ ∈ [1 − z_p, 1), let H = {r < p : z_r > θ}, and say that the source u *counts at θ* if z_{r₁} > θ. If u counts at θ, then r₁ ∈ H divides u, and u has the prime factor r₃ ≥ p. If c is divisible by a prime of H, then w_{<p}(c) > θ. By Lemma 9.24,
 #{c ∈ J : w_{<p}(c) > θ} ≥ #{c ∈ J : some prime of H divides c} ≥ #{u ≤ L : some prime of H divides u, u has a prime factor ≥ p} ≥ #{sources u of this case that count at θ}.
Integrating over θ ∈ [1 − z_p, 1) gives Σ_{c ∈ J} ℓ(w_{<p}(c), z_p) ≥ Σ_u ℓ(w_{<p}(u), z_p), the sum on the right running over the sources of Case B with this p. Since J ⊆ I/p and ℓ ≥ 0, the left side is at most Σ_{c ∈ I/p} ℓ(w_{<p}(c), z_p), the inner sum of the pair (p, 1). So that inner sum is at least the sum of the terms of the elements of Case B with this p.

Each a ∈ S with Ω(a) = 3 belongs to exactly one case and one prime p, and the pairs (p, 1) and (p, 2) for different p are different. Summing gives (∗). The last sentence of the proposition follows with the least admissible Y, for which Y = (2 + o(1)) n and π(Y − 1) = O(n / log n). ∎

*Checks* (referee 16, with its own code; no failure anywhere).
- Lemma 9.24 at every window position for all 952 sets H of primes below 50 with product ≤ 20,000 (7·10¹⁰ cases), with negative controls that do detect violations. At most about 20% of the allowance was used.
- The injection of Step 3, built explicitly.
- (∗) in 8.5·10⁹ windows with exact arithmetic, and in an adversarial search over weights and window positions. The largest ratio of left side to right side was 1/3.
- g itself, for every set of up to 4 numbers ≤ 30 with Ω ≤ 3.

Referee 15's earlier, unfinished tests also found no failure.

*What this does not reach.* An element with four prime factors needs, at a pair (p, 1), a source u with two prime factors below p, and Lemma 9.24 does not handle such sources. The four-factor case reduces to one statement, (H4), in `four/NOTES.md` (Proposition F there, not refereed). (H4) passed every test and is not proved. The window-free sufficient condition (★) proposed for it there is false: referee 15 found counterexamples from p = 29, L = 124 on. Each further prime factor needs another statement of this kind, so Proposition 9.25 is a special case and not a step that the existing tools extend.
