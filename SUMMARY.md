# Erdős Problem #708: summary of results and open questions

*As of 17 November 2026. Produced with an AI system (Claude). No human mathematician has read any of it. This summary goes with the longer note (`note/erdos708_note.md`) and the code in this repository; the note has the full proofs and the records of every check.*

*"Refereed" below means that an independent AI referee agent, given the text but no verdict and using its own code, found no error, or found only minor errors that have since been repaired. That is not a substitute for a human check.*

**Status of each item.**
* Items 1 to 4 and item 6 have each had at least one AI referee pass. The last part of item 3 (19 ≤ n ≤ 24) has had two.
* Item 5:
  * Theorem G has had one AI referee pass.
  * The claim that (M) holds for p ≤ 17 (Theorems H and H′) is **not refereed**: referee 18 was started on 17 November 2026 but stopped without a report; its partial code and logs are in `working_archive/referee18/`.
  * The counterexample to (M) and the failure of its restricted form are exact computations. The p = 113 counts and the restricted form were confirmed by one AI referee pass with its own code.
  * The claim that the shortfall grows rests on a model checked against exact values, and on model-free lower bounds at a few cases.

**Prior work.**
* The main result of item 1 is not new: it is in Ziming Wang's work (see item 1).
* Related bounds for restricted sets:
  * H. Chen's repository (version 14, September 2026) proves (H_2) for weights supported on at most four primes and for several five-prime configurations.
  * Wang states that when the sources use at most five primes in total, the fractional cost is at most 2n and the integer cost at most 2n + 4.
  * Neither contains, or is contained in, the results of items 5 and 6.

Notation: A is a set of n integers ≥ 2 with largest element M, I = {x+1, …, x+M}, and g(A, x) is the least |B| with B ⊆ I and ∏A | ∏B.

## 1. The rounding loss in the hinge route is of lower order (already in Wang 2026)

**Prior work.** The main result of this item is not new. Ziming Wang's repository *erdos-708-interval-divisor-covers* (version 1.0.0, 21 October 2026; AI-assisted, not peer reviewed; https://github.com/science-prince/erdos-708-interval-divisor-covers) proves a fractional-to-integer transference theorem with the same consequence: g(n) ≤ min{10n, ⌈cn⌉ + π(⌈cn⌉) − 1} with Chen's threshold c = 56501/6400, so g(n) ≤ 8.83n + O(n / log n).
* Priority for the step from c + 1 to c belongs to Wang. I found the argument below independently and learned of Wang's work afterwards.
* I include it for two reasons: its lower-order term π(Y − 1) is slightly smaller than Wang's for 2 ≤ c < 3, and the sharper form at the end of this item is used later.
* I do not know whether that sharper form is in Wang's paper.

Let (H_c) be the hinge inequality of H. Chen's paper: for completely additive w with weights in [0, 1], every m and every window I of length m,
Σ_{k ≤ m} (w(k) − c)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺.

**Claim (found independently; see Wang above).** If (H_c) holds for some c ≥ 2, then g(n) < cn + π(Y − 1) for any integer Y ≥ 3 with Y − π(Y − 1) ≥ cn. So g(n) ≤ cn + O(n / log n), instead of (c + 1 + o(1))n.

*Idea.* Split A into S (all prime factors < Y) and T (some prime factor p ≥ Y).
* Apply the LP and vertex rounding to S only; then only π(Y − 1) primes are rounded.
* For a ∈ T take any multiple of p, distinct among elements with the same p, plus a fresh multiple of a/p. a/p has at least p ≥ Y multiples in I, which is more than everything used so far.

*Consequences.*
* g(n) ≤ 9.7n + O(n / log n) from the Lean-checked threshold 97/10.
* g(n) ≤ 8.83n + O(n / log n) from the refereed one. This, and 10n for every n, are already in Wang's work.
* (H_2), which is Conjecture 7.1 of Chen's paper, would give g(n) ≤ (2 + o(1))n, so the route is not limited to 4n. As far as I can tell from a reading of Wang's paper that I have not checked line by line, his "raw" transference theorem gives this conclusion too.

*A sharper form.* Place the multiples of the large primes last, by counting. Then for any integer Y ≥ 3, with s the number of elements of A all of whose prime factors are below Y: g(A, x) < 2n + (c − 2)s + π(Y − 1), provided every element with largest prime factor p ≥ Y has p ≥ cs + π(Y − 1) + #{a ∈ A : Y ≤ P⁺(a) ≤ p}. With c = 97/10: if only o(n) elements of A have all prime factors ≤ (1 + ε)n, for some fixed ε > 0, then g(A, x) ≤ (2 + o(1))n. So the open case is sets with a positive proportion of elements having no prime factor above (1 + ε)n.

## 2. A matching statement that gives 2n

Write k ~ b if k / gcd(k, b) is 1 or a prime.

**Lemma.** If there is an injection μ : A → I with a ~ μ(a) for all a ∈ A, then g(A, x) ≤ 2n.

*Proof idea.* Put gcd(a, μ(a)) at μ(a). Each a is then missing at most one prime, and since Σ_{b ∈ I} v_p(b) ≥ v_p(M!) ≥ Σ_{a ∈ A} v_p(a), the missing single prime units fit on free units by counting.

For A = {2, …, M} the same injection gives (H_2) for that window and all weights, because w(μ(k)) ≥ w(k) − 1.

**Evidence that such an injection exists for all of {2, …, M}:**
* every window for every M ≤ 22 (all x modulo lcm(1, …, M), about 958 million windows);
* about 1,420 sampled windows with M up to 4000. These include random windows, windows with exactly tight supply, windows with one or two highly divisible centres, and greedy-sieve windows. In the last kind, the count of elements free of primes ≤ M/2 reaches 350 against the limit π(M) + 1 = 368 at M = 2500.

**Known obstruction.** Composites need window elements with a prime factor ≤ M/2. So the statement for all of {2, …, M} fails once a window has more than π(M) + 1 elements free of such primes.
* Given Engelsma's admissible 459-tuple of span 3240 (the (458, 3240) constellation of Holt, arXiv:2605.19165; not verified by me), this already happens at M = 3241. By Hensley–Richards it happens for all large M.
* It concerns the Hall set of all composites, so only sets filling nearly the whole window.

## 3. g(n) ≤ 2n for n ≤ 24

**Claim.** For n ≤ 24 the injection of item 2 always exists, so g(n) ≤ 2n for n ≤ 24.

**Lemma (smooth sets).** Let X be any finite set of 11-smooth integers ≥ 2 and W any set of consecutive positive integers with |W| ≥ max X. Then there is an injection μ : X → W with k ~ μ(k).

*Proof idea.* Induct on the primes 2, 3, 5, 7, 11 in this order, with the stronger statement S_i: sets with prime factors in {p_{i+1}, …, 11} can be matched to elements of W coprime to Q_i = p_1 ⋯ p_i. With p = p_{i+1}:
* composite multiples of p are divided by p, matched in W/p (same level, smaller maximum), then multiplied back;
* composites prime to p are matched by S_{i+1} to elements prime to Q_i p;
* primes take any unused element prime to Q_i.

The three groups cannot collide. The primes fit because the number of {p_{i+1}, …, 11}-smooth integers in [2, L] never exceeds the least number of integers coprime to Q_i among L consecutive ones. That inequality is a finite check plus a trivial tail. It is tight at L = 3, 5, 7, 11 and first fails for the prime 13 (at L = 13, since 13 consecutive integers may contain none coprime to 2310).

*From the lemma to the claim, n ≤ 14.* Suppose X ⊆ A has |N(X)| = h < |X| ≤ 14. For k ∈ X and p | k, the multiples of k/p in I (at least p of them) all lie in N(X), so p ≤ h ≤ 13. If 13 | k₀ ∈ X, then N(X) is exactly the 13 multiples of δ = k₀/13 and M < 14δ. Every k/p is then a multiple of δ, so X ⊆ {2δ, …, 13δ} and |X| ≤ 12, a contradiction. So X is 11-smooth, and the lemma matches it into N(X).

In general, if the lemma holds for s-smooth sets and p′ is the next prime, the same argument gives g(n) ≤ 2n for n ≤ p′ + 1.

*15 ≤ n ≤ 18.* Now h ≤ 17. A multiple of 17 is excluded as above, and two multiples of 13 would share at least 9 window elements, which is impossible. So X has exactly one multiple of 13, say 13δ, and N(X) is the set of at least 13 multiples of δ plus a set E of at most 4 further elements.
* The construction in the lemma sends each k to a multiple of k/P⁺(k). Let q ≤ 11 be a prime with q ≥ P⁺(δ) and qδ ∉ X. The lemma applied to (X ∖ {13δ}) ∪ {qδ} gives qδ a host among the multiples of δ, and 13δ can take that host: a contradiction.
* So all such qδ lie in X. Their facets qδ/p (p | δ) force more than 4 elements outside the multiples of δ, except in two tight configurations that are excluded by comparing distances.
* If 13 | δ, each facet of the other elements meets the multiples of δ at most once. So every facet of every other element has at most |E| + 1 ≤ 5 multiples in I, and a count gives at most 0, 1, 3, 8, 15 other elements for |E| = 0, …, 4, against the 13 + |E| needed.

The full proof is about a page.

*19 ≤ n ≤ 24.* Now h ≤ 23. Three further ingredients:
* (i) Two different progressions of multiples in I with at least 13 terms each have a union of at least 24 elements. So there is a single δ, and every element of X with a prime factor ≥ 13 is pδ.
* (ii) The induction of the lemma also works for 13-smooth sets, except when all of the following hold: some c with 13c ∈ X has exactly 13 multiples in the window, P⁺(c) ∈ {7, 11, 13}, and the class {qc : q prime, P⁺(c) ≤ q ≤ 13} has more elements than hosts c·j with j free of primes below P⁺(c). So 13 can serve as a proxy prime, and multiples of 17 and 19 are excluded as in the previous paragraph.
* (iii) If a prime ≥ 13 divides δ, pick j₀ coprime to 210 among the cofactors. Then δj₀ is adjacent to no 11-smooth element of X (a facet dividing δj₀ would have to divide δ/13 and is too small), so the lemma leaves one element unmatched. One tight sub-case needs a separate count.

With exactly one multiple of 13, the conditional lemma can only fail at c = δ. The facets then force h ≥ 24, or h = 23 with N(X) inside a lattice in which only three elements are possible. This part is about three pages. It stops at 24 because (i) needs h < 24, and a multiple of 23 is rigid only for h = 23.

**Corollary for sets of any size.** If every element of A is 11-smooth or has at least |A| neighbours in I (for instance a prime factor ≥ |A|), then g(A, x) ≤ 2|A|: match the smooth elements by the lemma and add the others greedily.

*Computer checks of the claim for n ≤ 24.* A counterexample would be a set X of integers ≤ M whose neighbourhood in a window of length M has fewer than |X| elements and at most 23 elements. No such set exists:
* in any window for any M ≤ 75 (exhaustive; two independent programs up to 39, one beyond);
* in about 650 million further windows with M up to 3,000, including 336 million built around the configurations where the proof has no slack.

## 4. The hinge inequality with threshold 2 holds for every 0/1 weight

Let P be a set of primes and Ω_P, ω_P the number of prime factors from P with and without multiplicity. For the weight 1 on P and 0 elsewhere, (H_2) reads Σ_{k ≤ M} (Ω_P(k) − 2)⁺ ≤ Σ_{b ∈ I} (Ω_P(b) − 1)⁺.

**Claim.** This holds for every set P of primes, every M and every window I of length M. (Chen's repository lists threshold 4 for 0/1 weights; a literature search on 12 November 2026 found no earlier proof of threshold 2.)

*Proof sketch.* It is enough to prove it with ω_P in place of Ω_P (an elementary comparison). Write Δ(I; P) for the right side minus the left side with ω_P. For a finite set Q of primes and L ≥ 0, let z₀(L; Q), z₁(L; Q), z₂(L; Q) be the numbers of u ≤ L divisible by exactly 0, exactly 1, and at least 2 primes of Q. Put P_{<q} = {r ∈ P : r < q} and n_q = |P_{<q}|.

(a) Count b by (smallest prime q of P dividing b, another prime p of P dividing b), and k by (second smallest, another larger). This gives Δ(I; P) = Σ_{q < p in P} [Z_{qp} − z₁(L; P_{<q})], where L = ⌊M/(qp)⌋ and Z_{qp} is the number of multiples b of qp in I whose cofactor b/(qp) is free of P_{<q}. The cofactors form a window of length at least L.

(b) For a window J of length L there is the exact identity #{j ∈ J free of Q} = z₀(L; Q) − z₂(L; Q) − E₁ + Δ(J; Q). Here 0 ≤ E₁ ≤ |Q| is the number of primes of Q with one more multiple in J than in [1, L].

(c) Define Λ(M; P) = Σ_{q < p in P, L ≥ 1} min( z₀(L; P_{<q}), n_q + Λ(L; P_{<q}) ), with L = ⌊M/(qp)⌋. Induction on M then gives

  Δ(I; P) ≥ z₂(M; P) − Λ(M; P) for every window I of length M.

The induction uses (a), (b) for the shorter windows, Z_{qp} ≥ 0, and Σ_{q<p} [z₀ − z₁](L; P_{<q}) = z₂(M; P). The point is that the induction hypothesis is this lower bound itself, not just Δ ≥ 0. In sieve language: every window of length L contains at least z₀(L; Q) − |Q| − Λ(L; Q) integers free of Q.

(d) Unrolling the recursion, Λ(M; P) ≤ Σ_D min(n_r, z₀(⌊M/∏D⌋; P_{<r})). The sum runs over all sets D of an even number ≥ 2 of primes of P with ∏D ≤ M, and r = min D.

(e) This sum is at most z₂(M; P). Send the i-th unit of D to ∏D · v_i, where v₁ < v₂ < … are the integers v ≤ ⌊M/∏D⌋ all of whose prime factors are below r and which are divisible by at most one prime of P.
* There are enough of them. If ⌊M/∏D⌋ < r, every v free of P_{<r} qualifies; otherwise 1 and the n_r primes of P below r qualify.
* The |D| largest prime factors of the image are the elements of D. Two sets D ⊂ D′ cannot give the same image, because the two or more primes of D′ ∖ D would divide v.
* All images are ≤ M and have at least two primes from P.

Hence Δ ≥ 0. The bound in (c) is attained: for P = {2, 3, 5} and M = 15 the minimum of Δ over all windows is 3 = z₂ − Λ.

*Checks.* An independent AI referee re-derived every step and found no error. With its own programs:
* the minimum of Δ over every window position in 438,228 pairs (P, M) was never below z₂ − Λ;
* the injection in (e) was built in about 111,500 instances;
* the inequality itself (with multiplicity) held in about 53,600 windows found by an adversarial search, for example for all primes in (7, b] with Σ 1/p between 0.84 and 1.60.

*What this does not give.* The reduction of item 1 needs (H_2) for all weights in [0, 1]. By linear programming duality, that is the fractional form of g(n) ≤ 2n. The 0/1 weights are only the cuts of a flow problem. What the claim gives is that all prime factors of all k ≤ M, except two per k, can be assigned to distinct prime factors of window elements (the same prime to the same prime), leaving one prime factor of each window element unused.

## 5. A matching statement that would give (H_2) for every weight, and a counterexample to it

An earlier reduction for weights counted without multiplicity is in Section 9.8 of the note: a dominance statement and a weight-free matching, with a computable lower bound that was never negative in tests. It is not proved, not refereed, and is superseded by the statement below.

For a prime p write m_p(u) for the p-smooth part of u (the product of its prime powers for primes below p).

**Statement (M).** For every prime p, every L ≥ 1 and every set J of L consecutive positive integers, there is an injection φ from {u ≤ L : u has a prime factor ≥ p} into J with m_p(u) | φ(u) for every u.

In words: the numbers up to L that have a prime factor ≥ p can be sent to distinct elements of any L consecutive integers, each to a multiple of its own p-smooth part. The p-smooth numbers themselves must be left out; including them would make the statement false (compare the smooth-number obstruction of Erdős and Pomerance, 1980).

**Claim (Theorem G; one AI referee pass, no error found).** (M) implies, for every weight z_q ∈ [0, 1] **with multiplicity**, every M and every window I of length M,
Σ_{b ∈ I} (w(b) − 1)⁺ ≥ Σ_{2 ≤ k ≤ M} (w(k) − z_{P⁺(k)} − 1)⁺ ≥ Σ_{k ≤ M} (w(k) − 2)⁺.
So (M) implies (H_2), and with item 1 (or Wang's theorem) it gives g(n) ≤ (2 + o(1))n.

*Proof idea.* The proof is one page.
* Telescope (w(k) − 1)⁺ over the prime factors of k in increasing order, one term per prime power.
* The terms belonging to the j-th copy of a prime p are indexed by the window I/p^j, of length ⌊M/p^j⌋. So they can be compared with the same terms on [1, ⌊M/p^j⌋] by (M) at that length.
* Exactly one term per k is lost: the last copy of its largest prime.

**Claim ((M) for p ≤ 17; not refereed: a referee pass was started but did not finish).** (M) holds for every prime p ≤ 17, for every L and every window. Hence (H_2) holds, with multiplicity, for every weight that is zero on the primes above 17.
* Chen's repository (version 14, September 2026) already proves (H_2) for weights supported on at most four primes and for several five-prime configurations. This claim covers all weights on the seven primes up to 17.
* Wang's bound for sources using at most five primes in total (fractional cost ≤ 2n, integer cost ≤ 2n + 4) is a bound on the cost of covering, not (H_2) itself. It neither contains nor is contained in this claim.

*Proof idea.* Serve the classes (the sources with the same p-smooth part) one prime exponent at a time, in a fixed order of the primes.
* Each step then needs one inequality for numbers free of a set S of primes: every window of length ℓ contains at least as many integers free of S as there are integers t ≤ ℓ that are free of S and not p-smooth.
* Each of these inequalities is a finite computation over one period.
* With the primes in increasing order this works up to p = 11; in decreasing order it also works for p = 13 and 17. For p = 19 no order of the primes works (computed).
* Because Jacobsthal's function of the primorial grows faster than linearly, no order of this kind can work for all large p.

*Tests of (M) itself.* No failure at any of these sizes:
* every window position for p ≤ 41 at small L (about 7.8 million windows, by an AI referee's own program);
* random and structured windows;
* the up-sets {m_p > X} on centred windows up to L = 3·10¹³;
* exact certificates for p = 19 at eleven values of L.

**But (M) is false for p = 113 (computed exactly; the counts were reproduced by one AI referee with its own code).**
* Take L = 3·10¹⁸ and the centred window J = N + [−a, a′], where a = ⌊(L − 1)/2⌋, a′ = L − 1 − a, and N is divisible by q^e > L for every prime q < 113.
* Take X = ⌊L/1356⌋ = 2,212,389,380,530,973.
* There are S = 214,941,171,975 numbers u ≤ L with a prime factor ≥ 113 whose 113-smooth part exceeds X.
* But only H = 214,744,268,486 elements of J have 113-smooth part greater than X.
* Each such u must go to a multiple of its smooth part, so (M) would need H ≥ S.

It also fails at L = 10¹⁹, and for p = 151 at L = 10¹⁹ (computed exactly, not refereed).

The counts use the fact that m_p(N + i) = m_p(|i|) in this window, and they reduce to counting p-smooth numbers, which was done exactly. Checks:
* against direct counts on actual integers at small L;
* against an independent program up to 10¹⁴;
* the result was recomputed with two different splits of the primes, which gave identical counts.

What survives:
* the share of the allowance used seems to converge for p = 19 and 23, and (M) is claimed for p ≤ 17 above;
* the hinge inequality (H_2) is not refuted;
* Theorem G remains a correct implication.

**The restricted version fails too (computed; one AI referee pass with its own code).** The application to Erdős's question needs (M) only for the at most n sources per (p, j) that come from a set A with 2n < max A < 8n³. That does not save it.
* The bound max A < 8n³ caps L only from above. So H + 1 sources of a violating up-set, with A = {p·u} ∪ {p·L}, already give a counterexample with n = H + 2.
* The smallest exact one is a new counterexample to (M) at p = 101: L = 10¹⁹, X = ⌊L/1212⌋, H = 145,768,280,312 < S = 145,890,520,903. So n ≈ 1.46·10¹¹ and max A ≈ 10²¹.
* Take the weights z_q = log q / log X for q < p and a tiny z_p. Then the exact per-group inequality in the proof of Theorem G fails too. But it loses at most about 0.1% of n on these examples, because it needs Hall's condition only averaged over thresholds.
* Where it can be computed exactly (L ≤ 10¹⁹), the share of a group's sources that cannot be placed is below 1%.
* The saddle-point formula of Hildebrand and Tenenbaum for smooth-number counts reproduces every exact profile to within 10⁻⁴, and it predicted the p = 101 case before it was computed.
* Used further out, the formula puts the unplaceable share at about 15% for n ≈ 10²⁰, 54% for n ≈ 10⁷⁰ and 83% for n ≈ 10²⁸¹. These instances are still inside the allowed range.
* Lattice-point counts that use no model give lower bounds 0.155, 0.540 and 0.823 at three of these cases.
* A heuristic suggests the share tends to 100%.

So per-group matchings (Hall conditions) cannot reach (2 + o(1))n, even allowing a shortfall of o(n). Beyond the certified cases this is heuristic. Per-group *weighted* inequalities with a loss of o(n) are not ruled out. (H_2) itself is not touched.

## 6. The case of at most three prime factors

**Lemma H (one AI referee pass, no error found).** Let p be a prime, H a set of primes below p, and J any L consecutive positive integers. Then
#{c ∈ J : some prime of H divides c} ≥ #{u ≤ L : some prime of H divides u, and u has a prime factor ≥ p}.
* Equivalently: J contains at most as many integers free of H as [1, L] does, plus the number of u ≤ L that are divisible by a prime of H and have all prime factors below p.
* With H = all primes below p, this is a corrected π(x + y) ≤ π(x) + π(y) for p-rough numbers that holds in every interval.
* In the language of item 5, it is (M) for the up-sets generated by sets of primes.

*Proof idea.* Sort the elements divisible by a prime of H by their smallest such prime a. For each a this is a count of integers free of the smaller primes of H in the window J/a.
* The sieve bound of item 4(c) bounds each count from below, with a loss.
* The losses for a are sent injectively to distinct integers k ≤ L with largest prime factor a. This is the injection of item 4(e), with the prime a put in front.

**Claim (Proposition T; one AI referee pass, no error found).** Let Y ≥ 3 be an integer with Y − π(Y − 1) ≥ 2n. If every element of A whose prime factors are all below Y has at most three prime factors counted with multiplicity, then g(A, x) < 2n + π(Y − 1) for every x. In particular g(A, x) ≤ 2n + O(n / log n) for every set A of n integers, each with at most three prime factors (with multiplicity).

*Related work.* Chen's version 14 proves (H_2) for weights on at most four primes and for some five-prime configurations. Wang states fractional cost ≤ 2n and integer cost ≤ 2n + 4 when the sources use at most five primes in total. Both restrict the number of distinct primes involved. Proposition T instead restricts the number of prime factors of each smooth element and allows any number of primes overall. Neither kind of restriction contains the other.

*Proof idea.* The reduction of item 1 uses the hinge inequality only once, for one weight, in the form Σ_{a ∈ S} w(a) ≤ 2|S| + Σ_{b ∈ I} (w(b) − 1)⁺. Since w(a) ≤ 2 + (w(a) − 2)⁺, it is enough to show Σ_{a ∈ S} (w(a) − 2)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺.
* For a = r₁ r₂ r₃ (r₁ ≤ r₂ ≤ r₃) the left term is at most (z_{r₁} + z_{r₂} − 1)⁺.
* Split the right side, by the telescoping of item 5, into one sum for each pair (p, j).
* If r₁ = r₂ = p, the terms fit in the pair (p, 2) by a trivial count.
* If r₁ < r₂ = p, write the term as an integral over a threshold θ and apply Lemma H with H = {r < p : z_r > θ} to the window I/p, using the pair (p, 1).

*Checks (by the referee's own programs).* No failure:
* Lemma H at every window position for all 952 sets H of primes below 50 with product at most 20,000 (7·10¹⁰ cases), with negative controls that do detect violations;
* the injection built explicitly;
* the inequality of the proof in 8.5·10⁹ windows with exact arithmetic, plus an adversarial search; the largest ratio of left side to right side was 1/3.

*What it does not reach.* An element with four small prime factors needs, at a pair (p, 1), sources with two prime factors below p, and Lemma H does not cover them. That case reduces to one more statement of the same kind, which passed every test and is not proved.

## Questions

1. For |A| ≤ M/2, does a saturating matching (item 2) always exist? That would give g(n) ≤ 2n. With Chen's theorem for max A ≥ 8n³, a Hall deficiency of o(n / log n) over 2n < max A < 8n³ would already give (2 + o(1))n.
2. Is the count of elements free of primes ≤ M/2 the only obstruction for the full set {2, …, M}?
3. For which s does the smooth-set lemma of item 3 hold?
   * It fails for s ≥ 1620 (at M = 3241, given the tuple above).
   * My proof stops at s = 11. For s = 13 the induction breaks only when some 13c ∈ X has exactly 13 multiples of c in the window.
   * Each further prime would extend the range of n by the simple argument (13 → 18, 17 → 20, 19 → 24, 23 → 30); the case analysis above reaches 24 without it.
4. Is item 3 already known? (Item 1 is; see the prior-work note there.)
5. Is the claim of item 4 known? Is the sieve bound in (c) known?
6. Statement (M) of item 5 is false for p = 101, 113 and 151, and so is the restricted version that the application needs.
   * Is it true for every p up to some bound? It is claimed above for p ≤ 17 (not yet refereed). The computations suggest it holds for p = 19 and 23. A model suggests the centred windows break it from p = 41 on, but not for p ≤ 37.
   * More to the point: does Theorem G's per-group weighted inequality hold up to a loss of o(n) in every window?
   * Or is there an argument for (H_2) that uses the weights of different primes together?
   * A literature search found nothing close to either. The nearest relatives seem to be the matchings of Erdős and Pomerance (1980) and the coprime mapping theorem of Pomerance and Selfridge (1980).
7. Is Lemma H of item 6 known?

The longer note (`note/erdos708_note.md`) and the code are in this repository.
