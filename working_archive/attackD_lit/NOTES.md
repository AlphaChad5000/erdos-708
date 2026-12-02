# attackD_lit: literature search for Erdős #708, Statement (M), (H_2) and Lemma 9.24

*Searched 12 November 2026. Everything here is read-only: nothing was posted, no account was used. "Source says" means I read it in the source, and theorem numbers are the source's own. "Inference" means my own reasoning about how a result relates to (M), Lemma 9.24 or (H_2); no source claims these inferences. Section numbers such as 9.18 and 9.24 refer to `erdos708_note.md`.*

---

## 0. Short answer

1. **No source I found proves, refutes or nearly proves (M), (H_2) (Chen's Conjecture 7.1) or Lemma 9.24.** Every source that mentions (H_2) calls it open; the most recent is dated 12 Nov 2026. #708 itself is open.
2. **Priority warning: this matters for the note.** Ziming Wang posted a paper on GitHub (dated 20 Oct 2026, released as v1.0.0 on 21 Oct 2026). It contains a *fractional-to-integer transference theorem* whose substance is the note's **Theorem R and Corollaries 1–3**:
   * if every boxed LP value is at most c|A| with c ≥ 3, then g(n) ≤ ⌈cn⌉ + π(⌈cn⌉) − 1;
   * a "raw envelope" version, for constants ≥ 2, gives g(n) ≤ K_n + π(2K_n) − 1 and limsup g(n)/n = limsup (LP value)/n.

   With Chen's threshold 56501/6400 this yields g(n) ≤ 8.83n + O(n/log n) and g(n) ≤ 10n for all n. Through the hinge-to-LP lemma (which Wang credits to Chen's rounding notes), (H_2) would then give (2+o(1))n. So the note's claim that the leading constant falls from c+1 to c is **not new** as of 21 Oct 2026. The note's error term π(Y−1), with Y ≈ cn, is slightly sharper than Wang's π(2K_n) for 2 ≤ c < 3. Details are in §1.
3. **Closest classical literature** (§§2–3):
   * Erdős–Pomerance 1980 (matching 1..n to distinct multiples). Its smooth-number obstruction is exactly why (M) has to leave out the p-smooth u.
   * Pomerance–Selfridge 1980 (coprime mapping theorem). It is the only exact theorem I found that holds for every N and every window of N consecutive integers; it is proved by a greedy algorithm plus Jacobsthal-type counts.
   * Few-multiples constructions: Erdős–Selfridge, Ruzsa, van Doorn–Li–Tang. They show the correction term in (M) and in Lemma 9.24 is necessary, and they are consistent with both.
   * Hensley–Richards. For G = {primes < p}, (M) is an upper bound of Hensley–Richards type for rough numbers in a window.
   * Jacobsthal-function bounds. They limit any per-class argument.
4. **Most promising technique** (§5):
   * (a) The Pomerance–Selfridge proof architecture.
   * (b) An inference: a *defective* version of (M), in which at most O(1) sources (or o(log p) sources) per (p, L, J) stay unmatched, appears to be enough for g(n) ≤ (2+o(1))n. By the König–Ore formula it becomes form (b) of Prop. 9.18 with an additive constant. This needs checking against Section 3 of the note.

---

## 1. Current status of #708 and of Chen's Conjecture 7.1

**erdosproblems.com/708.** A direct fetch returns 403. I read it through a third-party proxy mirror (`kelaenderkoe.pages.dev/linux-https-www.erdosproblems.com/708`, fetched 12–13 Nov 2026).
* The problem text gives only the Erdős–Surányi lower bound (2−o(1))n, g(3) = 4 and Gallai's g(2) = 2, with references [ErSu59], [Er92c], [Er92e]. No upper bound is recorded.
* "View history" lists one earlier revision, 2025-10-20, which differs only in formatting.
* The forum has **1 comment**: Lech Mazur, 6 May 2026. It reports GPT-5.5 Pro output pointing out that the wording "|B| = g(n)" should read "|B| ≤ g(n)" (example: A = {2,…,n+1}, I = {1,…,n+1}).
* There is **1 proof claim**: Haoyu Chen, 2026-09-05. It is a partial result (12n, and 11n refereed but not formalised) and is explicitly "not a resolution".
* A second mirror (`primereboot.pages.dev`, "last verified 16 Jan 2026") labels #708 "SOLVED". Every other source contradicts this, and I treat it as an error of the mirror.

**teorth/erdosproblems database.** Last commit 12 Nov 2026. #708: open, last_update 2025-08-31, not formalised. Related problems:
* #650: solved 2026-03-06.
* #648: solved 2026-02-04.
* #709, #710, #711, #860: open.

**Chen's repository** (`chy4pro/erdos-708-explicit-upper-bounds`), read through the GitHub API.
* Last push 2026-10-12. There have never been any issues or pull requests.
* Zenodo concept DOI 10.5281/zenodo.22267395: the latest version is v14 (8 Sep 2026).
* 8 Sep 2026 (Section 19, all refereed by AI, not formalised):
  * (H_2) for at most four active primes;
  * (H_2) for five primes when at most one is "multilevel";
  * (H_2) under a per-prime weight cap 2/(N−1);
  * (H_2) for arbitrary multilevel systems on {2,3,5,7,p};
  * no pointwise non-negative divisor certificate exists at six primes;
  * an incidence-graph bound g(A,x) ≤ n + β (β the cycle rank), with a K_{2,t} family attaining it;
  * the global threshold was lowered to 280923567/32000000 ≈ 8.779, which does not change the 11n bound and is not recorded as a result.
* 11–12 Oct 2026: a partial Lean formalisation of Section 18. CI run 38186242356 kernel-checks only the conditional reduction `g_le_11n_of_hinge` and two numeric cards. The README of `lean/` says `Hinge883`, and hence g ≤ 11n, is **not** formalised.
* So the state is unchanged: 12n is kernel-verified; 11n is refereed but not formalised; Conjecture 7.1 is open.

**Ziming Wang**, `science-prince/erdos-708-interval-divisor-covers`, v1.0.0 (21 Oct 2026). Main paper: "Fractional-to-Integer Transference and Five-Prime Bounds for Interval Divisor Covers", dated 20 Oct 2026; AI assistance is disclosed. Source says:
* **Theorem 1.1:** c ≥ 3 and L_cap ≤ c|Q| for all instances ⇒ g(n) ≤ ⌈cn⌉ + π(⌈cn⌉) − 1. With c = 56501/6400 this gives g(n) ≤ 8.82828125n + O(n/log n), and g(n) ≤ 10n for all n.
* **Raw transfer theorem:** g(n) ≤ K_n + π(2K_n) − 1, where K_n = ⌈max_{m ≤ n}(ℓ(m) + 2(n−m))⌉ and ℓ is the worst raw LP value. Also limsup g/n = limsup h/n = limsup ℓ/n.
* For sources using at most five primes in total, the fractional cost is at most 2n and the integer cost at most 2n + 4.
* M ≥ 16n² ⇒ τ ≤ 2n. This improves Chen's 8n³.
* The construction keeps the smooth sources, handles one large prime of each other source integrally, and puts the cofactors on fresh multiples. This is the same idea as the split A = S ∪ T in the note's §3.
* Wang states that the unrestricted 2n bound and the asymptotic coefficient 2 both remain open. *Inference:* this anticipates the note's Theorem R and Corollaries 1–3. It does not touch (M), Theorem G, Theorem E, Theorems H and H′, Lemma 9.24 or Prop. 9.25. Wang's five-prime result is an LP bound, not (H_2) itself, and it neither contains nor is contained in the note's Theorem H′ (which covers all weights on the primes ≤ 17).

**Erdős Problem a Day** (erdosproblemaday.com; run by Patrick White with Claude; all checking is by AI, none by humans).
* 11 Aug 2026: AI-generated rounds on the companion constant c_n of #708 (Erdős–Surányi: c_2 = 1, c_3 = √2). Claims c_4 = … = c_11 = 2 and c_n ≤ 2n/11 + 14/11, partly via van Doorn–Li–Tang.
* 12 Nov 2026: an independent kernel replay of Chen's Lean proof of 12n, which passed. It also reports a slip in Chen's barrier (Prop. 18.9): the example is right for the hinge form, but the reduction uses a form in which p² counts twice. The page offers a replacement: 60 consecutive primes 1049…1483, with 182.9 > 145. It also gives a family with g(n) ≥ ⌊3n/2⌋ − 1 for n ≥ 4, which is weaker than (2−o(1))n asymptotically. It mentions Wang's claim and D. Preil's notes (`dpreil-ydlp/open-problems`, 15 Oct 2026, "Claude Fable 5.1 directed by D. Preil"), which reportedly rediscover two of Chen's results. I could not open Preil's notes.

**Other sources.**
* google-deepmind/formal-conjectures PR #4388 (statement of #708): opened 3 Jul 2026, approved 5 Oct 2026, "awaiting-author" since 8 Oct, not merged. There is no 708.lean on main.
* `vibemathing/problem-…-708` (6 and 8 Sep 2026): scaffolding for an AI pipeline; I saw no mathematics there.

**arXiv.** I searched the arXiv API and the web for Surányi, "distinct multiples", "coprime mapping/matching", products of consecutive integers, and #708. **No arXiv paper on #708** turned up. Relevant 2026 papers: 2601.16972 (van Doorn), 2603.28636 (van Doorn–Li–Tang), 2606.19863 (van Doorn–Tang), 2607.10431 (Kominers), 2610.37512 (Alekseyev–Beyer de Ryke) and 2603.27990 (Tao); see below.

**AI work on #708, summarised.**
* Chen: GPT-5.6, GPT-6, Qwen and Claude.
* Wang: Codex and LLMs.
* Erdős Problem a Day: Claude.
* Preil: Claude.
* Mazur: GPT-5.5 Pro.

None of them claims (H_2), (M) or 2n.

**Status, 12 Nov 2026.** #708 is open.
* Best kernel-verified bound: g(n) ≤ 12n (Chen).
* Best written bounds: 10n for all n, and 8.83n + O(n/log n) (Wang, resting on Chen's unformalised H883).
* Lower bounds: (2−o(1))n (Erdős–Surányi 1959); small cases g(4) ≥ 5, g(5) ≥ 6 (Chen).
* (H_2): open.

---

## 2. Matching integers to multiples (or to coprime partners) in intervals

### 2.1 Erdős–Pomerance 1980
P. Erdős, C. Pomerance, *Matching the natural numbers up to n with distinct multiples in another interval*, Indag. Math. 42 = Proc. KNAW A 83 (1980) 147–161. I read it in full (renyi.hu 1980-13.pdf, OCR).

*Definitions in the source:* f(n) is the least integer such that (n, f(n)] contains distinct a_1, …, a_n with i | a_i. f(n, m) is the least h such that (m, m+h] contains such a system, so f(n) = n + f(n, n). Example: f(10) = 24.

*Results:*
* **Theorem 1:** f(n)/n → ∞.
* **Theorem 2:** f(n) > (2/√e + o(1)) n √(log n / log log n).
* **Theorem 3:** f(n) < (2 + o(1)) n √(log n); refined in (11) to (1.7398… + o(1)) n √(log n).
* **Theorem 4:** f(n, m) ≤ 4n(√n + 1) for all m. The authors conjecture n^{1+o(1)}.
* **Theorems 5–6:** bounds for the average of f(n, m) over m. Theorem 5 uses Tenenbaum's density of integers with a divisor in (n/2, n].
* **Lemma 1 (the smooth-number obstruction):** if the interval (nk/y, n] contains more y-smooth integers than (n, nk], then f(n) > nk. The reason: a y-smooth i in (nk/y, n] must go to a multiple a_i with a_i/i < y, so a_i is itself y-smooth.
* All upper bounds use the König–Hall theorem. Theorem 3 compares valences: every source has at least as many neighbours as any target. Theorem 4 repeatedly peels off a target of high valence and assigns a whole block to it.

*Relation (inference):*
* EP is the closest classical relative of (M). Its Lemma 1 is precisely the obstruction that (M) avoids. If p-smooth u were sources of (M), their demand would be m_p(u) = u, and Lemma 1-type counting would break the matching. This is the note's "positive control" in 9.9.
* So (M) cannot be strengthened to "u ↦ a multiple of u", and leaving out exactly the p-smooth numbers is the natural fix.
* EP neither implies nor contradicts (M).
* EP's valence criterion does not apply directly to (M). A source u has at least ⌊L/m_p(u)⌋ ≥ p neighbours (because u ≥ p·m_p(u)), but a window element with a large smooth part is a neighbour of very many classes.
* EP's Theorem 4 peeling is a cousin of the note's greedy with "protected hosts" (Lemma 9.20).

**Follow-ups on f(n, m) (#710, #711).**
* W. van Doorn, arXiv:2601.16972 = Integers 26 (2026) #A7. **Theorem 1:** max_m f(n,m) − f(n,n) > 0.36 n log n / log log n. This settles the Erdős–Pomerance conjecture (6) of [Er92c], part of #711. **Lemma 2:** kn + f(kn, kn) ≤ k²n + f(n, k²n). This "diagonal transfer" by scaling resembles the passage from J to J/p^j in Theorem G and Prop. 9.19.
* S. D. Kominers, arXiv:2607.10431 (11 Jul 2026). **Theorem 1.1:** liminf (F(n) − f(n,n))/(n log n) ≥ 1/e, with F(n) = max_m f(n,m). So (1/e − o(1)) n log n ≤ F(n) ≪ n^{3/2}. The method is the EP smooth-number obstruction at heights m ≍ n log n, using Hildebrand–Tenenbaum local estimates for smooth numbers. *Inference:* again an obstruction that needs smooth sources, so it does not apply to (M). It does show that windows far from 0 can be relatively poor in smooth numbers, which is the kind of window a proof of (M) must survive in the classes with a large smooth part.

### 2.2 Distinct multiples for arbitrary sets: #650, #709 and Erdős–Selfridge
* **Erdős–Surányi 1959** (read in Hungarian OCR, with its German summary). Any 2a_n consecutive integers contain distinct multiples of at least √n of the a_i, and (log n)^α ≪ f(n) ≪ √n. This f(n) is #709's function: the least f such that every f(n)·a_n consecutive integers contain distinct multiples of all a_i. The formal-conjectures file for #709 adds that van Doorn's #711 bound gives f(n) ≫ log n / log log n.
* **W. van Doorn, Y. Li, Q. Tang**, arXiv:2603.28636 (30 Mar 2026), solves #650.
  * **Theorem 2.1:** for every set A of m positive integers and every open interval of length 2·max A, at least f(m) = min(m, ⌈2√m⌉) elements can be matched to distinct multiples, and this is sharp.
  * **Lemma 2.3** is the König–Ore deficiency formula: max matching = |A| − max_S (|S| − |Γ(S)|).
  * **Theorem 3.1:** f(st) ≤ s + t. The construction is A = {M + i + jD}, D = lcm(1..st), with x chosen by the generalised CRT so that the multiples coincide; Remark 3.3 extends it to length (3−ε)·max A.
  * The paper also cites Erdős–Selfridge: f(m²) ≤ 2m.
* *Relation (inference):* in these constructions every modulus has only 2 or 3 multiples in the window, so the cofactors are bounded.
  * In form (b) of Prop. 9.18 with G = A and p larger than every prime factor of A, all multiples of A up to L = 2·max A are p-smooth (cofactor ≤ 2 < p). So the right side is 0, and (M) holds trivially there.
  * Generally, a source of (M) has a cofactor with a prime ≥ p. Its smooth part is therefore at most L/p, so the modulus has at least p multiples in the window.
  * **A counterexample to (M) therefore needs progressions with at least p terms each, and every classical few-multiples construction I found lives in the regime of bounded cofactors.** This agrees with the note's "possible shape for a counterexample" in 9.9.

### 2.3 Multiples of sets of primes (closest to Lemma 9.24)
* **EP 1980 §6** (source says):
  * f_P(n), the length needed so that (n, f_P(n)] holds distinct multiples of the π(n) primes up to n, equals 2p_{π(n)}, except at n = 4 and n = 10.
  * h_P(n) = max_m f_P(n, m) satisfies h_P(n)/n ≪ √(n/log n).
  * Erdős–Selfridge, using Brun's method: limsup h_P(n)/n ≥ 3. For every k there are k² primes p_1 < … < p_{k²} with only 2k multiples in some interval of length (3−o(1))p_{k²}. Erdős 1992 adds that every interval of length 2p_{k²} contains at least 2k such multiples; this is the √-phenomenon behind #650.
  * The paper asks whether there is a constant c such that any interval of length cn contains π(n) − π(n/2) distinct multiples of the primes in (n/2, n].
* **Erdős 1992** ([Er92c], pp. 36–37, read in OCR): reports a forthcoming paper of **Ruzsa, "Few multiples of many primes"**. For every t and n > n_0 there are n primes p_1 < … < p_n and an interval of length t·p_n that contains fewer than about c(n log n)^{1−1/t} multiples of these primes (exponent as far as the OCR is legible). I could not locate Ruzsa's paper. Formal-conjectures #860 records "Ruzsa proved h(n)/n → ∞" (citing [Er92c, p. 36]); #860 is open.
* *Relation to Lemma 9.24 (inference):* these constructions show that the uncorrected statement "every window has at least as many multiples of H as [1, L]" fails, by any constant factor (Ruzsa). Lemma 9.24 counts on the right only those u ≤ L that have a prime factor ≥ p > max H. In the constructions as described (primes of comparable size, intervals of length t·p_n), every H-multiple up to L has cofactor below p, so the right side is 0. **Lemma 9.24 is consistent with them, and they show its restriction to u with a large prime factor is essential.**

### 2.4 The Pomerance–Selfridge coprime mapping theorem and its follow-ups
C. Pomerance, J. L. Selfridge, *Proof of D. J. Newman's coprime mapping conjecture*, Mathematika 27 (1980) 69–83. I read it in full (math.dartmouth.edu/~carlp/newman.pdf, OCR).
* **Theorem 1:** for every N and every interval I of N consecutive integers there is a bijection f: {1,…,N} → I with gcd(i, f(i)) = 1. Earlier work: Daykin–Baines 1963 for I = {N+1, …, 2N}; Chvátal 1971 for N ≤ 1002.
* **Theorem 2**, the engine. For odd k with 1 < k ≤ 2n−1 and k ≠ p_1(n) (the largest prime ≤ 2n−1): D(φ(k)/k, n) ≤ E(k, n).
  * D(u, n) = #{odd l ≤ 2n−1 : φ(l)/l ≤ u}.
  * **E(k, n)** = the number of integers coprime to k that every set of n consecutive integers is guaranteed to contain, i.e. the minimum over windows.
* **§2 algorithm.**
  * The odd arguments are taken in increasing order of φ(k)/k, and each gets the least free even element of I coprime to it. Theorem 2 guarantees a free one.
  * The even arguments 2k are then handled by induction. What is left of I is a run of consecutive odd numbers; the map j ↦ (j + m)/2, with m the product of the odd primes ≤ N/2, turns it into an interval of ⌊N/2⌋ integers while keeping divisibility by odd primes.
  * The authors also state a simpler greedy (sort all b by φ(b)/b and take the least free coprime element), which they could not prove always succeeds.
* §§3–7 prove Theorem 2 with explicit Legendre-type lower bounds for E(k, n) (Lemmas 1–2; their exact form is not legible in the OCR copy I read), the sets J_t(P) (credited to Erdős 1946, Theorem 3), and Rosser–Schoenfeld estimates.

Follow-ups (source says):
* Bohman–Peng, arXiv:2109.09860: a coprime matching exists between any two intervals of length 2m in [n] when m = exp(Ω((log log n)²)); applied to the lonely runner conjecture.
* Pomerance, arXiv:2111.07157 ("Coprime matchings"): the same with m > c(log n)². Its proof uses Iwaniec's result (Demonstratio Math. 11 (1978) 225–231): an interval of length c₁(k/φ(k)) ω(k)² log ω(k) contains at least ω(k)² integers coprime to k.
* Pomerance (2203.03085) and Sah–Sawhney (2203.06268) count coprime permutations.
* McNew–Pomerance: "matchable" divisor sets.
* Alekseyev–Beyer de Ryke, arXiv:2610.37512 (27 Oct 2026). D(n) has a coprime matching with an arithmetic progression P of length τ(n) **iff for every prime p | n, at most τ(n)/(ν_p(n)+1) terms of P are divisible by p**. In other words, Hall's condition reduces to single primes. The proof shows that a matrix with entries ∏_i (ζ_i^{a+bt} − 1)^{ν_{p_i}(d)} has non-zero determinant, by reducing it to a Vandermonde determinant.

*Relation (inference):*
* Coprimality is not divisibility, so none of these implies or contradicts (M).
* Structurally, however, Pomerance–Selfridge is the closest precedent: an **exact matching theorem for every length N and every window**, proved by a greedy in a fixed order plus a per-step inequality "initial-segment count ≤ worst-window count".
* E(k, n) is exactly the note's Zmin_S(ℓ) in (R_S) of Prop. 9.23, with S the primes of k. Their Theorem 2 is a cumulative relative of the note's (P) and (R_S).
* Alekseyev–Beyer de Ryke is the analogue of hoping that, in Prop. 9.18(b), principal up-sets ↑g suffice. For (M) principal up-sets are trivial (the window has at least ⌊L/g⌋ multiples of g), so the content of (M) is entirely in non-principal up-sets. Their determinant method is a tool I had not seen applied to divisibility graphs.

### 2.5 Matching u to a multiple of a divisor of u: where (M) sits
| divisor required of φ(u) | status |
|---|---|
| u itself, all u ≤ n, window (m, m+n] | fails in general (EP 1980; f(n) ≫ n√(log n/log log n)) |
| k/p for *some* prime p \| k, all k ≤ m | **false** (Chen, Prop. "three strengthenings that fail" (a): m = 20000, a window with 2270 integers free of primes ≤ m/2 against π(m)+1 = 2263) |
| m_p(u), only u with P⁺(u) ≥ p | **(M): open, not in the literature** |
| 1 (any injection) | trivial |
| coprime to u (a different relation) | true (Pomerance–Selfridge) |
| divisors d of a fixed n, into (n, 2n] | trivial: b_d = n + d (EP 1980 §6) |

Related, but not accessed: Grimm's conjecture (distinct prime divisors of consecutive composites; Erdős–Selfridge 1971, Ramachandra–Shorey–Tijdeman 1975, Laishram–Murty) is a Hall-type matching from a window to divisors, i.e. the reverse direction.

---

## 3. Sets of multiples, short intervals, superadditivity, Hensley–Richards, Jacobsthal

* **R. R. Hall, *Sets of Multiples*, Cambridge Tracts 118 (1996).** Not accessed beyond the Cambridge Core table of contents: 0. First ideas; 1. Besicovitch and Behrend sequences; 2. Derived sequences and densities; 3. Oscillation; 4. Probabilistic group theory; 5. Divisor density; 6. Divisor uniform distribution; 7. H(x,y,z). The introduction is about asymptotic densities of sets of multiples.
* **Besicovitch (1934), Davenport–Erdős (1936/1951), Erdős–Hall–Tenenbaum (J. reine angew. Math. 454 (1994)), Tenenbaum and Ford on H(x,y,z).** I know these as standard results but did not re-read them: sets of multiples need not have a density, the logarithmic density always exists, and the density of integers with a divisor in (y, 2y] tends to 0.
* *Inference:* this whole theory concerns densities. For finite G, M(G) is periodic, and window counts equal L·d(M(G)) plus a bounded error that depends on lcm(G). **I found no exact finite theorem comparing multiples of a set in an arbitrary window with [1, L], and nothing on superadditivity of the counting function of a set of multiples** (several targeted searches). Form (d) of Prop. 9.18 appears to be new as a statement.
* **Hensley–Richards**, *Primes in intervals*, Acta Arith. 25 (1974) 375–391 (full text not accessed). Under the prime k-tuples conjecture, π(x+y) ≤ π(x) + π(y) fails. Their function ρ*(x) is the maximal number of integers in an interval of length x that survive sifting by one residue class for each prime ≤ x, and it exceeds π(x). Chen's paper says this holds for x ≥ 3159 and by an unbounded amount, citing Hensley–Richards and Gordon–Rodemich.
  * Recent work on the prime case: Chahal–Elma–Fellini–Vatwani–Vo, arXiv:2503.02766 (Acta Arith. 223 (2026)), unconditional and RH ranges where π(x+y) ≤ π(x) + π(y) holds; Alkan, Integers 22 (2022) #A53.
  * *Relation (inference):* for G = {primes < p}, (M) reads Z_p(J) ≤ Φ_p(L) + Ψ_p(L) − 1 (the note's 9.9). That is a subadditivity statement for rough numbers with an allowance equal to the smooth count. For rough numbers sifted by a fixed set of primes, the uncorrected inequality fails *unconditionally*, because by the CRT every admissible pattern occurs (Chen's Prop. (a)–(c)). I found no source that states or tests the corrected form.
  * Size check (inference): when u = log L/log p is large, the excess of a window over [1, L] and the allowance Ψ_p(L) ≈ Lρ(u) are both tiny compared with L/log p. Fundamental-lemma sieve errors are of order L·V(p)·u^{−cu} with c < 1, which is larger than Lρ(u) ≈ L·u^{−u}. **Sieve methods cannot reach (M) for large u**, which is consistent with the note finding nothing analytic.
* **Jacobsthal function.** Iwaniec (1978): h(k) ≪ (k log k)². Ford–Green–Konyagin–Maynard–Tao, *Long gaps between primes*, JAMS 31 (2018) 65–105: J(T) ≫ T log T log₃T / log₂T. Erdős, Math. Scand. 10 (1962) 163–170. The bounds are checked against Erdős #970 and the FGKMT abstract.
  * *Relation (inference):*
    * The note's remark "orders cannot finish the problem" (9.9) rests on these bounds. The last step of an order would need j(∏_{q<p} q) ≤ 2p, and the lower bounds make that false for every large p, as the note says.
    * More generally, any per-class bound of the form "every window of length ℓ has at least z₀(ℓ; Q) − |Q| integers free of Q" fails for Q = {primes < p} and large p. At ℓ ≈ J(p) a window has no Q-free element, while z₀(ℓ; Q) ≥ π(ℓ) − π(p) ≈ ℓ/log ℓ ≫ p (log₃p/log₂p) ≫ |Q|. This is why the note's [C3] needs the extra loss term Λ.
* **A reformulation via truncated Möbius sums (inference; the identity was checked on 400 random cases with p ≤ 19 and L ≤ 300, `attackD_lit/ident_check.py`).** Put P = ∏_{q<p} q, ε_d = N_J(d) − ⌊L/d⌋ ∈ {0,1} and M(n, T) = Σ_{d|n, d≤T} μ(d). Then

  Z_p(J) − Φ_p(L) = Σ_{d|P, d≤L} μ(d) ε_d − Σ_{b∈J, (b,P)>L} M((b,P), L).

  The first sum is at most the number of squarefree p-smooth d ≤ L with μ(d) = +1, which is well inside the allowance Ψ_p(L) − 1. So (M) for G = {primes < p} reduces to bounding −Σ M((b,P), L) over the window elements whose small-prime radical exceeds L. Heuristically, such elements become rare at a super-exponential rate in u, like the smooth numbers that make up the allowance. The function M(n, T) is the subject of Erdős–Hall, *On the Möbius function*, J. reine angew. Math. 315 (1980) (reviewed as: M(n,T) is usually 0), and of Maier, Trans. AMS 301 (1987) 649–664. I read only the reviews and abstracts.

---

## 4. Products of consecutive integers

* **Erdős–Surányi 1959**, Mat. Lapok 10, 39–48 (read in OCR, Hungarian, with German summary).
  * Origin: Problem 6 of the 1954 Schweitzer competition; the question goes back to Gallai (1948).
  * The counterexample for b) is a = 7·11, b = 7·13, c = 11·13 in an interval around 6·7·11·13, so g(3) ≥ 4 (the paper proves g(3) = 4).
  * The (2−ε)n construction takes all p_i p_j, i ≤ j, for ℓ primes with 2p_1 > p_ℓ and a CRT-placed interval.
  * It also gives the bounds for f(n) listed in 2.2.
  * The summary says it remains open whether still worse cases can occur. **There is no upper bound for g(n).**
* **Erdős 1992**, *Some of my forgotten problems in number theory*, Hardy–Ramanujan J. 15, 34–50 (read). It restates g(n), offers $100 / 1000 rupees for g(n) < (2+ε)n, and states c_n (c_2 = 1, c_3 = √2), f(n) (#709), the EP f(n; m) problems (#710, #711), h_P (#860) and the Selfridge and Ruzsa results above.
* **Sylvester–Schur:** every k consecutive integers greater than k contain one with a prime factor > k (formal-conjectures #961). **Erdős–Selfridge 1975:** a product of two or more consecutive integers is never a perfect power (standard; not re-read). **Tao**, arXiv:2603.27990 (2026), "Products of consecutive integers with unusual anatomy": intervals whose product is divisible by the square of its largest prime, etc. (abstract only). *Inference:* none of these bears on (M) or (H_2). They concern prime factors of the window product, not divisibility of a given product.
* **Problem #648** (Cambie, arXiv:2503.22691) concerns the longest sequence 2 ≤ a_1 < … < a_t < n with decreasing largest prime factors, which is ≍ (n/log n)^{1/2}. It is unrelated to #708 except that it also calls its function g; **it is not a variant of the Erdős–Surányi function.** The real neighbours of #708 are #709 (f(n)), #650, #710, #711 and #860.
* Long intervals: Chen proves 2n when a_n ≥ 8n³; Wang proves 2n when M ≥ 16n² (see §1).

---

## 5. Most promising tool or technique

**(a) The Pomerance–Selfridge architecture (best structural match).** It proves an exact matching statement for every N and every window by:
1. a fixed processing order by "host density" (φ(k)/k);
2. a per-step guarantee that the worst window holds enough hosts (E(k,n)) against the cumulative demand of the items already processed (D(φ(k)/k, n));
3. explicit Legendre-type bounds for E(k, n), with computation for small cases;
4. an induction on the prime 2 that routes the odd arguments into a single residue class of the window, so that the unused part of the window is again a progression and can be mapped back to an interval.

How this maps onto the note:
* Steps 1–2 correspond to the greedy with protected hosts and to (P), (R_S) in Props. 9.21–9.23.
* Step 4 corresponds to Prop. 9.19. Its missing piece is that the unused multiples of q do not form a structured set, which is exactly what the Pomerance–Selfridge trick arranges.
* Concrete suggestion (inference, untested): in the induction of Prop. 9.19, first route the sources not divisible by q into the non-multiples of q in J. Then place the sources q·u₁ by (M) at length ⌊L/q⌋ on J/q, instead of the reverse order the note uses. For q = 2 the odd elements of J map to an interval under j ↦ (j + m)/2, with m a product of high powers of the odd primes below p, and this keeps the odd smooth parts. The statement left to prove is then an (M)-type inequality for odd sources ≤ L into a window of about L/2 elements.

**(b) Approximate (M) may be enough (inference; check against §3 of the note).**
* Theorem G uses (M) once for each pair (p, j) with z_p > 0, at L = ⌊M/p^j⌋. If at most δ sources stay unmatched, Step 3 loses at most δ·z_p ≤ δ, so (H_2) holds with an additive error Σ_{(p,j)} δ(p, ⌊M/p^j⌋).
* Theorem R uses the hinge inequality only once ([C1]), for a weight supported on the primes p < Y = (2+o(1))n.
* The case M ≥ 16n² is settled (Wang), so log M ≤ 2 log(4n), and the number of pairs is at most Σ_{p<Y} 2log(4n)/log p = (4+o(1)) n/log n.
* Therefore, provided the error passes additively through the "Value" step:
  * a **defective (M), with at most C unmatched sources for every (p, L, J), would give g(n) ≤ 2n + O(n/log n)**;
  * δ ≤ ε log p would give (2 + 4ε + o(1))n.
* By the König–Ore formula (van Doorn–Li–Tang, Lemma 2.3; Bondy–Murty, Exercise 16.2.8(b)), defective (M) is exactly Prop. 9.18(b) with "− δ" added on the right.
* Caveat: the size check in §3 (Hensley–Richards item) shows that sieve methods give errors far above O(1) for large u, so this relaxation does not by itself make (M) accessible to analytic methods. It does weaken what a combinatorial argument must deliver. For example, the negative blocks for p = 19 in 9.9 are each short by at most 3; what is still needed is a bound on how many such blocks an up-set can have.

**(c) What a counterexample to (M) would have to look like (from §2.2–2.3).** Every classical "few multiples in a window" construction (Erdős–Selfridge, Ruzsa, van Doorn–Li–Tang) has bounded cofactors, and (M) forgives all of them. A counterexample needs smooth moduli of size at most L/p, each with at least p multiples in the window, and many coincidences among these progressions. I found no construction of this kind in the literature.

**(d) Speculative.** The Vandermonde-determinant method of Alekseyev–Beyer de Ryke (Edmonds-type: a non-zero symbolic determinant implies a perfect matching) and the truncated-Möbius identity of §3 are the only genuinely new handles I found. I have not tried either on (M).

---

## 6. What I could not access or verify

* erdosproblems.com: direct fetches return 403. Page, forum, proof-claims and history were read only through a third-party proxy mirror. web.archive.org is blocked for the fetch tool.
* R. R. Hall, *Sets of Multiples* (only the table of contents and the introduction blurb).
* Hensley–Richards 1974 full text: the matwbn PDF I fetched had no text layer. I relied on Chen's citation and on summaries of Richards (BAMS 1974).
* Besicovitch 1934, Davenport–Erdős, Erdős–Hall–Tenenbaum 1994, Tenenbaum's and Ford's papers on H(x,y,z): not re-read.
* Erdős–Selfridge 1971 (Grimm) and Ramachandra–Shorey–Tijdeman: not accessed. Ruzsa, "Few multiples of many primes": not located; known only from Erdős 1992.
* Iwaniec 1978: known only through Pomerance's use of it and through Erdős #970. Erdős–Hall 1980 and Maier 1987: reviews and abstracts only.
* Pomerance–Selfridge Lemmas 1–2: the OCR is garbled, so the exact form of the E(k, n) bounds was not read.
* The Erdős–Surányi 1959 OCR is partly garbled; the formulas for f(n) are taken from the German summary and from Erdős 1992.
* Wang's Chinese companion paper and his evidence files: not read. Preil's notes: GitHub API rate limit; second-hand only. I did not rerun Wang's or Chen's verification scripts.
* Acta Arithmetica version of Chahal et al.: paywalled; arXiv version only.

---

## 7. Sources (all accessed 12–13 Nov 2026)

* Erdős Problem #708 page, forum, proof claims and history, through the mirror https://kelaenderkoe.pages.dev/linux-https-www.erdosproblems.com/708 (original https://www.erdosproblems.com/708).
* Database: https://github.com/teorth/erdosproblems (data/problems.yaml).
* Chen: https://github.com/chy4pro/erdos-708-explicit-upper-bounds (README, lean/README.md, paper/main.tex, commit log); https://doi.org/10.5281/zenodo.22267395 (v14).
* Wang: https://github.com/science-prince/erdos-708-interval-divisor-covers (README, docs/RESULTS.md, papers/main-paper/*.tex).
* Erdős Problem a Day: https://erdosproblemaday.com/day/708-valuation-cover-c4 and https://erdosproblemaday.com/day/708-chen-12n-refereed-and-a-k2t-window-at-every-size
* Formal conjectures: https://github.com/google-deepmind/formal-conjectures (ErdosProblems 648, 650, 709, 710, 711, 860, 961, 970) and PR #4388.
* P. Erdős, J. Surányi, Mat. Lapok 10 (1959) 39–48: https://users.renyi.hu/~p_erdos/1959-07.pdf
* P. Erdős, Hardy–Ramanujan J. 15 (1992) 34–50: https://hrj.episciences.org/125/pdf
* P. Erdős, C. Pomerance, Indag. Math. 42 (1980) 147–161: https://www.renyi.hu/~p_erdos/1980-13.pdf
* C. Pomerance, J. L. Selfridge, Mathematika 27 (1980) 69–83: https://math.dartmouth.edu/~carlp/newman.pdf
* C. Pomerance, CANT 2026 slides on coprime matchings: https://math.dartmouth.edu/~carlp/cant26.pdf
* arXiv: 2601.16972 (van Doorn); 2603.28636 (van Doorn–Li–Tang); 2607.10431 (Kominers); 2606.19863 (van Doorn–Tang); 2109.09860 (Bohman–Peng); 2111.07157 (Pomerance); 2203.03085 (Pomerance); 2203.06268 (Sah–Sawhney); 2610.37512 (Alekseyev–Beyer de Ryke); 2503.02766 (Chahal et al.); 2503.22691 (Cambie); 2603.27990 (Tao).
* E. Alkan, Integers 22 (2022) #A53: https://math.colgate.edu/~integers/w53/w53.pdf
* Hensley–Richards record: https://eudml.org/doc/205282 ; Hall, *Sets of Multiples*, table of contents: https://www.cambridge.org/core/books/sets-of-multiples/introduction/044A78687537069AD829231451539C18
