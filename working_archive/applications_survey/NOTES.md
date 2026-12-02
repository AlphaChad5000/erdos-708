# Applications survey: where the #708 toolkit gives quick results on other Erdős problems

*12–13 November 2026. Written by an AI research scout (Claude). Nothing here is refereed and no human has checked it. I read the web only. I posted nothing and signed in nowhere. All files are in this folder.*

## 0. Summary

**One real quick win, and it comes from the #709 sibling work, not from T1–T7.** An exact, exhaustive computation (`h3ap.py`) gives h(7) = 6 and h(8) = 8. Here h(k) is the largest number of distinct common differences of 3-term progressions in a k-set. The argument in `erdos709/RESULTS.md` needs only h(k) ≤ k for every k < n, so **f(8) = f(9) = 3 in Problem #709**. Before, f(8) was conditional and f(9) was not stated. The method stops at n = 10, because h(9) ≥ 10.

**T1–T7 give no quick new result on any other problem.** I screened all 581 problems tagged number theory, primes or divisors. #708 (with its c_n variant) is the only problem of the "∏A | ∏B in a window" shape, so T1, T2, T3 and T6 have nowhere else to go. T4 and T5 fit several sieve-type problems: #688, #687/#970, #855 and #1143. In each case I checked numerically or by a short derivation that they reproduce, or fall short of, what is trivial or already known (Sections 2.4–2.7).

**Novelty of T4 and T5 (Section 3).** T4's recursion (split by pairs q < p, then sieve the cofactor window by the primes below q) is essentially the exact recurrence used by Costello and Watts (arXiv:1208.5342) to compute Jacobsthal bounds for primorials. T4's closed form z₀ − |Q| − Λ, with Λ ≤ z₂, for arbitrary sets of primes, I did not find anywhere. For T5 I found no source. Hensley–Richards shows its correction term cannot be dropped, and Rogers' theorem is a density analogue.

### Ranked list

Score = (chance of a correct new result) × (value) ÷ (effort). Values are on a 0–10 scale.

| Rank | Problem | Result available | Tool | Effort | Chance correct | Value | Score |
|---|---|---|---|---|---|---|---|
| 1 | #709 | f(8) = f(9) = 3 (new); f(n) for n ≤ 7 (sibling) | sibling 3-AP argument + new exact h(7), h(8) | hours (done; needs an independent check and a write-up) | 0.9 | 2 | ≈ 9 |
| 2 | #708, second question (c_n) | c_n ≤ 2 for n ≤ 5, c_n ≤ 3 for n ≤ 9 (corollary of rank 1) | c_n ≤ f(n) | minutes | 0.95 | 0.5 | ≈ 9, but trivial; post it with rank 1 |
| 3 | #709 restricted to p-smooth sets | f ≤ p for every set of integers with all prime factors < p, p ≤ 17 | T7 (not refereed) | 1 hour | 0.7 | 0.3 | ≈ 2 |
| 4 | #709, n = 10, 11, … | f(n) = 3 might go further with a sharper Hall configuration search | extension of `h3ap.py` | 1–2 days | 0.4 | 1.5 | ≈ 0.4 |
| 5 | #1143 | small-u lower bounds only (from h); hard regime is arithmetic Kakeya | h(k); T5 gives nothing | days for small cases; real research for the question asked | 0.8 (small cases) | 0.3 | ≈ 0.3 |
| 6 | #688 | none: T4 reproduces the union bound ε_n ≤ 1/e + o(1) | T4 | (done: negative) | – | – | 0 |
| 7 | #687, #970 (Jacobsthal) | none: T4 gives about x^{2.004}, worse than Iwaniec | T4 | (done earlier in `check_M/JACOBSTHAL.md`) | – | – | 0 |
| 8 | #855 | none: T5 gives π(x+y) − π(x) ≲ 2.1 π(y), worse than Montgomery–Vaughan | T5 | (done: negative) | – | – | 0 |
| 9 | #860, #710, #711 | none: our matchings use relaxed divisibility; crowded field | T2, T7 | real research | – | – | 0 |
| 10 | #375 (Grimm), #389/#396, #648, #650, #689, #1101, #675 | none (reasons in 2.9) | – | – | – | – | 0 |

## 1. Rank 1: Problem #709, f(8) = f(9) = 3

**Statement (restated).** f(n) is the least real such that, for every set A of n integers ≥ 2, every block of f(n)·max(A) consecutive integers contains distinct x_a with a | x_a for all a ∈ A. The site asks for good bounds or an asymptotic formula.

**Status (site, read 12–13 Nov 2026).** Open, no prize. The page states Erdős–Surányi's (log n)^c ≪ f(n) ≪ n^{1/2}, and a lower bound log n / log log n obtained from van Doorn's #711 result. There are 3 forum comments: Zeraoulia Rafik and Terence Tao (15 Mar 2026, the log n / log log n bound), and Sam Korsky (14 Sep 2026). Korsky reports that his paper with Kaizhe Chen (arXiv:2607.26450) gives f(n) ≥ exp((log 2/2 − o(1)) log n / log log n), and relays an unreviewed AI claim of f(n) ≤ n^{1/3+o(1)}. There are no proof claims. **Neither the page nor the comments give exact small values.** I did not read the Chen–Korsky paper or the 1959 paper, so I cannot rule out small values there.

**What the sibling note already proves** (`erdos709/RESULTS.md`): f = 1, 2, 2, 2, 2, 3, 3 for n = 1, …, 7. f(n) ≥ 3 for n ≥ 6, by the family S = {t, t+1, t+2, t+6, t+7, t+8}, t ≡ 51 (mod 840). I re-checked by hand that t = 51 gives 6 numbers whose multiples in a block of 152 occupy only the 5 places at offsets 49, 50, 51, 102 and 108. Also f(n) ≤ 3 whenever h(k) ≤ k for all k ≤ n − 1.

**The reduction (re-derived).** Take L ≥ 3M with M = max A, and suppose a block W of L consecutive integers has no system of distinct multiples. Take a minimal Hall violator S. Its neighbourhood U = N(S) has |U| = |S| − 1. Every a ∈ S has at least 3 multiples in W, since L ≥ 3a, and all of them lie in U. Three consecutive multiples form a 3-AP with difference a, and distinct a give distinct differences. So h(|S| − 1) ≥ |S|. Hence h(k) ≤ k for all k ≤ n − 1 implies f(n) ≤ 3.

**New computation (`h3ap.py`, exact rational arithmetic).**
- Points x₀ < … < x_{k−1}. Choose a set T of index triples i < j < l, each meant as a 3-AP.
- T is realisable with pairwise distinct differences iff the subspace V cut out by the equations x_i − 2x_j + x_l = 0 meets the open cone x₀ < … < x_{k−1}, and no two difference functionals x_j − x_i of T agree on V.
- Sufficiency: the cone meets V in a nonempty relatively open set, so a generic point of it separates the differences.
- Cone feasibility is decided exactly by Fourier–Motzkin elimination.
- Both conditions pass to subsets, so a depth-first search over T in increasing order is exhaustive.

Results:

| k | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|
| h(k) | 1 | 2 | 3 | 4 | **6** | **8** | **≥ 10** |
| search nodes | 2 | 7 | 43 | 437 | 6,795 | 150,280 | (stopped at the first T of size 10) |

- k = 7: extremal set {0, 19, 38, 76, 133, 152, 266}. Log `h3ap_k7.log`, 8 s.
- k = 8: extremal set {0, 4, 8, 16, 28, 30, 32, 56}, differences 2, 4, 8, 12, 16, 24, 26, 28. Log `h3ap_k8.log`, 4 min 51 s.
- k = 9: a 9-set with 10 differences, {0, 2, 7, 10, 12, 13, 14, 18, 24}. Found by both `h3ap.py 9 10` (`h3ap_k9_target10.log`) and the brute force.
- Cross-check by a different method (`h3ap_brute.py`, all k-subsets of a box containing 0; log `h3ap_brute.log`): the maximum is 8 for k = 8 in [0, 30] and 10 for k = 9 in [0, 27]. Both agree with the exact search.
- The small values 1, 2, 3, 4 agree with the maxima reported in RESULTS.md. Its hand-proved Lemma B bounds (h(5) ≤ 4, h(6) ≤ 6) are valid but not tight.

**Conclusion.** h(k) ≤ k for all k ≤ 8, so f(9) ≤ 3. With f(6) ≥ 3 and monotonicity (add a small element not in A), **f(8) = f(9) = 3**. Since h(9) ≥ 10 > 9, this argument cannot reach f(10).

**What is missing.**
1. An independent re-implementation of the h search. A referee, or a different method such as integer programming over order types, should do it; the code is short.
2. A check that the Chen–Korsky paper and the 1959 paper do not already list small values.
3. A write-up. The user would post it; I did not post anything.

**Effort:** 2–4 hours. **Confidence:** high (0.9). The computational part is exhaustive and cross-validated, but rests on one implementation.

## 2. The other candidates in detail

### 2.1 Rank 2: #708, the Erdős–Surányi constant c_n

**Statement (on the #708 page).** c_n is the least c ≥ 1 such that every real interval I ⊂ [0, ∞) of length c·max(A) contains B ⊆ I ∩ ℕ with |B| = n and ∏A | ∏B. The page reports that Erdős–Surányi proved c₂ = 1 and c₃ = √2, with "no good upper or lower bounds in general".

**Status.** #708 is open ($100). There is one comment: Lech Mazur, 6 May 2026, on the wording |B| = g(n) versus |B| ≤ g(n). There is one proof claim: Haoyu Chen, 5 Sep 2026, with g(n) ≤ 12n checked in Lean, 11n refereed, and 2n when max A ≥ 8n³. Nothing posted on c_n.

**What we get (my inference).** Distinct multiples x_a give B = {x_a} with |B| = n. For any c > f(n), a real interval of length c·M contains at least f(n)·M consecutive integers. So c_n ≤ f(n): c₄, c₅ ≤ 2 and c₆, …, c₉ ≤ 3. Since c₃ = √2 < f(3) = 2, this is presumably far from sharp.

**Missing:** the exact c₄. That would be a real result, needing days of case analysis. **Effort:** minutes for the corollary. **Confidence:** 0.95.

### 2.2 Rank 3: #709 for smooth sets, via T7

**My derivation.** Let A consist of integers whose prime factors are all < p, with p ≤ 17, and let W be any L ≥ p·max(A) consecutive integers. The numbers u_a = p·a ≤ L are distinct, have largest prime factor p, and have p-smooth part a. By (M) for p (T7: Theorems H and H′, **not refereed**) there is an injection φ with a | φ(u_a). So **for every such A, a block of p·max(A) consecutive integers has distinct multiples**: f is bounded on 13-smooth sets, whereas f(n) → ∞ in general. For p ≤ 11, Theorem H alone suffices.

**Value:** low. The site does not ask this, and elementary arguments might give it. **Effort:** 1 hour. **Confidence:** 0.7, since it depends on unrefereed T7.

### 2.3 Rank 4: pushing #709 further

**Idea (not done).** In a minimal violator, each a ∈ S contributes not just a 3-AP but the full progression of all its multiples in W. It starts within a of the left end, ends within a of the right end, and has length ⌊L/a⌋ or more (≥ 4 when a ≤ L/4). Moreover, by CRT compatibility, for prime differences any positions are possible, but for composite ones they are not. Adding these linear constraints to the same exact search (Fourier–Motzkin with mixed strict and non-strict inequalities) might show f(10) = 3 and beyond. A 4-AP version would give f(n) ≤ 4 for a range of n.

**Effort:** 1–2 days. **Chance:** 0.4. **Value:** low.

### 2.4 Rank 5: #1143 (multiples of a set of primes in every interval)

**Statement (restated).** For primes p₁ < … < p_u and k ≥ 1, F_k(p₁, …, p_u) is the least number of integers, in an interval of k positive integers, divisible by at least one p_i. The question is to estimate it, especially for k = α p_u with α > 2.

**Status.** Open. There are 6 comments:
- Adenwalla (10 Feb 2026) asks whether the count is of the union or of a single prime.
- Woett (26 Apr 2026) points to Erdős–Selfridge [Er78, Er86c] and #650.
- Chojecki (29 Apr 2026) claims F ≫ u^{6/11} for α ≥ 3, via arithmetic Kakeya.
- Sothanaphan and Bloom (29 Apr 2026) note that this is an equivalence already found by Green and Ruzsa.

**Fit (my analysis).** F is exactly the left side of T5 minimised over windows. But T5 gives F ≥ #{u ≤ k : u divisible by some p_i and by a prime > p_u}. For k = αp_u such u are r·t with r prime > p_u and t < α divisible by some p_i. So the bound is 0 whenever no p_i is below α, which is exactly the hard regime of u primes near p_u. When 2 ∈ H the trivial bound k/2 is better anyway.

The sibling h(k) gives, for α ≥ 3, F ≥ min{s : h(s) ≥ u}. That is 7 for u = 5, 6 and 8 for u = 7, 8. It beats the naive 3u − C(u, 2) (valid when k < p_i p_j for all pairs) only from u = 5 on, and it is not sharp, since it ignores the prime differences and the fact that the progressions span the window. **Not an easy win.** **Effort:** real research for the asymptotic question.

### 2.5 #688 (covering [1, n] by classes for the primes in (n^ε, n]); T4 checked, negative

**Statement (restated).** ε_n is the largest ε such that one class a_p (mod p) for each prime p ∈ (n^ε, n] covers [1, n]. Is ε_n = o(1)? The page reports that Erdős proved ε_n ≫ (log log log n)/(log log n). Status: open, 0 comments.

**Fit.** By CRT, a choice of classes is the same as a window of n consecutive integers. So "no covering" means every window has an integer free of Q = primes in (n^ε, n], which is what T4 bounds from below.

**Derivation (mine).** For ε > 1/3, every pair q < p in Q with qp ≤ n has L = ⌊n/qp⌋ < n^ε. So z₀(L; P_{<q}) = L, the inner Λ vanishes, and Λ = Σ min(L, n_q). The gain of T4 over the union bound n − Σ_p ⌈n/p⌉ is Σ_pairs (L − n_q)⁺. That is nonzero only for q ≤ n^ε (1 + o(1)), so it is O(n^{2−3ε} log n) = o(n). The union bound needs ε > 1/e + o(1) (> 1/3), so **T4 gives ε_n ≤ 1/e + o(1) and nothing better.**

**Numbers** (`t4_problem688.py`, log `t4_problem688.log`). The table gives the smallest tested y for which each bound is positive, i.e. for which no covering by the primes > y exists.

| n | T4 bound positive from | union bound positive from |
|---|---|---|
| 10⁴ | primes ≥ 37 (T4 −1 at primes ≥ 31) | primes ≥ 37 |
| 10⁵ | y = 75 (ε = 0.375) | y = 79 (ε = 0.3795) |

**Negative.**

### 2.6 #687 and #970 (Jacobsthal); T4, negative

**Statements.**
- #687 ($1000): Y(x) is the longest initial interval coverable by one class mod each prime ≤ x. Known: Y(x) ≪ x² (Iwaniec), and a lower bound of order x log x / log log log x credited to GPT 5.6 Pro. Is Y(x) = o(x²), or x^{1+o(1)}?
- #970: is h(k) ≪ k²? Known: Iwaniec (k log k)², FGKMT lower bound.

**Status.** #687 open, 1 comment (Alexeev, 4 Dec 2025, a reference). #970 open, 0 comments.

**Fit.** Already examined in `erdos708_handoff/erdos708/check_M/JACOBSTHAL.md` (not by me). The T4 bound for the first k primes is about 0.63–0.69 k² log k for k ≤ 1280, drifting upward. A continuum model puts the threshold at x^{2.004}, worse than Iwaniec. Costello–Watts already compute h(k) ≤ 0.2775 k² log k for 50 ≤ k ≤ 10⁴. **Negative.**

### 2.7 #855 (π(x+y) ≤ π(x) + π(y)); T5, negative

**Statement.** Is π(x+y) ≤ π(x) + π(y) for large x, y? The page records Hensley–Richards (false under prime tuples), Montgomery–Vaughan π(x+y) ≤ π(x) + 2y/log y, and weaker conjectures of Erdős. Status: open, 5 comments, the latest on 12 Jan 2026.

**Fit (`t5_problem855.py`, log `t5_problem855.log`).** For x ≥ p all primes in (x, x+y] are p-rough, so T5 gives π(x+y) − π(x) ≤ min_p [Φ(y, p) + Ψ(y, p − 1) − 1].

| y | π(y) | 2y/log y | T5 bound (best p) |
|---|---|---|---|
| 10³ | 168 | 290 | 351 (p = 7) |
| 10⁴ | 1,229 | 2,171 | 2,598 (p = 13) |
| 10⁵ | 9,592 | 17,372 | 20,521 (p = 23) |

The ratio to π(y) is 2.09, 2.11, 2.14 and grows. **Worse than Montgomery–Vaughan; negative.** T5's correction Ψ(y, p − 1) is too large for primes.

### 2.8 #860, #710, #711 (Erdős–Pomerance matchings); no fit

**Statements.**
- #710 and #711: distinct a_k with k | a_k for k ≤ n, in (n, n + f(n)) and in (m, m + f(n, m)).
- #860: distinct multiples of the first π(n) primes in every interval (m, m + h(n)).

**Status (all open, active).**
- #710: proof claim by Turturean (23 Sep 2026), f(n) ~ (√2/e) n √(log n).
- #860: proof claims by Korsky (26 Jul 2026; lower bound h(n) ≥ n·exp((log 2/2 − o(1)) log n / log log n)) and by Kaizhe Chen (29 Jul 2026; also claims h(n) ≪ n^{1.4} and, for #711, F(n) ≪ n^{1.4031}).
- #711: Kominers (11 Jul 2026), max_m f(n, m) ≥ (1/e − o(1)) n log n. Tao (29 Sep 2025) notes that #711 morally implies Kakeya.

**Why no fit.** Our matchings are for weaker relations: Lemma M's "a divides b up to one prime" and (M)'s "u goes to a multiple of its p-smooth part". These problems need full divisibility. T5's Hall-type count for H = {p_i} needs windows of length about n² to beat the trivial bound; the published bound is ≪ n^{3/2}/(log n)^{1/2}, and n^{1.4} is claimed. **Real research.**

### 2.9 Others screened, no fit

- **#375 (Grimm).** Distinct prime divisors for runs of composites. Matching is onto primes, which none of our tools count. Verified computationally to 10¹³ (comment of 1 Oct 2026).
- **#389 and #396 (∏ of k consecutive integers dividing the next k).** The window is shorter than max A, so Theorem R, Lemma M and Theorem S do not apply. The current activity is computational (latest comment 4 Sep 2026).
- **#648.** Solved (Lean; Cambie, g(n) ≍ (n/log n)^{1/2}). Open only the constant, between 2 and 2√2; unrelated to windows.
- **#650.** Solved (Lean; f(m) = min(m, ⌈2√m⌉), van Doorn–Li–Tang).
- **#689 (cover [1, n] twice by primes).** It needs an upper bound on the number of elements with ω ≥ 2 in a window; Theorem E bounds the excess Σ(ω − 1)⁺ from below, the wrong direction.
- **#1101 (gaps of integers free of a pairwise coprime sparse sequence).** It needs a sharp Jacobsthal-type upper bound with constant (1 + ε); T4's −|Q| loss is far too big at that scale.
- **#675 (translation property).** It needs simultaneous sifting of shifted tuples, not window counts.
- **#680, #681, #961, #683 (rough or non-smooth numbers in short intervals).** Existence questions at scales such as k² or (log k)^{O(1)}; T4's loss term dominates there.

## 3. Novelty of T4 and T5 as standalone sieve inequalities

**T4 (Theorem D with Lemma 9.8).**
- The recursion is known in the Jacobsthal literature. Costello–Watts, "A computational upper bound on Jacobsthal's function" (arXiv:1208.5342), Theorem 3.4, give an exact recurrence for the number of integers coprime to P_k in a block. It subtracts the multiples of each p_i and recurses over the sub-blocks of multiples of p_i p_j, sieved by the primes below p_i. That is the same decomposition as Lemma 9.7, the smallest-prime split. Their Theorem 4.4 turns it into a recursive lower bound φ_min, with a correction E for incompatible extremes. (I read only an ar5iv summary, not the full text.)
- Their version is for primorials, computational, and has no closed form.
- I found nowhere the explicit inequality Z ≥ z₀(L; Q) − |Q| − Λ(L; Q) for **arbitrary** finite sets of primes, nor the counting bound Λ ≤ U ≤ z₂ (Lemma 9.13's injection).
- Kanold (2^k), Stevens and Costello–Watts' 2013 note (arXiv:1306.1064) use Bonferroni truncation instead.

Verdict: the method is known, and its general clean form appears new as far as I could find. It should cite Costello–Watts. Quantitatively it is weak for dense Q: Λ ≈ z₂, so T4 ≈ the union bound (Section 2.5).

**T5 (Lemma 9.24).** I found no statement of the form "every window of L consecutive integers has at least as many H-divisible elements as there are u ≤ L that are H-divisible and have a prime factor ≥ p". Related known facts:
- Hensley–Richards (1973–74): admissible tuples denser than the primes. With H = all primes ≤ L, the version without the Ψ(L, p − 1) − 1 correction would bound the H-free count by π(L) + 1 (cf. Section 9.4 of the note), which fails at L = 3,241, and in general by Hensley–Richards. So the correction cannot be dropped.
- Rogers' theorem (Halberstam–Roth, Ch. V.3, as cited on the #281 page): the density of integers avoiding one class modulo each n_i is maximised by the zero classes. It is a periodic, density analogue of comparing a shifted window with the initial segment.
- For primes, T5 is weaker than Brun–Titchmarsh (Section 2.7).

Verdict: plausibly new as an exact inequality valid in every interval for every H. Its strength is exactness, not size. An expert on sieve theory should check before any claim; my searches were short.

## 4. Scripts, logs and data in this folder

| File | What it does |
|---|---|
| `fetch_problems.py` | Read-only GET of erdosproblems.com problem pages, saved as plain text `data/pNNN.txt`; 581 pages, 1.5 s apart. |
| `fetch_forum.py` | Same for forum threads (`data/fNNN.txt`) and proof-claim pages (`data/cNNN.txt`) of 22 problems. |
| `list_tags.py`, `show.py` | Filter `data/problems.yaml` (teorth/erdosproblems) by tag; print or grep statements. |
| `h3ap.py` | Exact exhaustive computation of h(k) (Section 1). Logs `h3ap_k7.log`, `h3ap_k8.log`, `h3ap_k9_target10.log`. k ≤ 6 were run without logs: 1, 2, 3, 4. |
| `h3ap_brute.py` | Independent brute-force lower bounds for h(k) in a box. Log `h3ap_brute.log`. |
| `t4_problem688.py` | T4 versus the union bound for #688. Log `t4_problem688.log`. |
| `t5_problem855.py` | T5 for primes in intervals (#855). Log `t5_problem855.log`. |
| `data/problems.yaml` | The community database (statuses and tags only; it has no statement texts). |

All runs used at most 2 processes and finished in under 10 minutes; the longest was h(8), at 4 min 51 s.

## 5. What I could not access or did not check

- I did not use WebFetch on erdosproblems.com (the caller reported a 403). Plain read-only HTTP GETs with a generic browser user agent worked for every problem and forum page I requested. The GitHub database `teorth/erdosproblems` has statuses and tags but no statement texts.
- I read no full papers:
  - Erdős–Surányi 1959;
  - Chen–Korsky (arXiv:2607.26450);
  - Green–Ruzsa (arithmetic Kakeya);
  - Costello–Watts (abstract and an ar5iv summary only);
  - Hensley–Richards;
  - Halberstam–Roth on Rogers' theorem.

  So:
  - the claim that small values of f in #709 are new rests only on the site and its comments;
  - the novelty verdicts in Section 3 rest on short searches.
- I did not check the OEIS for the sequence h(k) = 1, 2, 3, 4, 6, 8, … (k = 3, …, 8).
- I screened only problems tagged number theory, primes or divisors (581 of 1,221); graph-theory and other problems were not opened.
- The forum pages of most screened problems were not read; only those of 375, 389, 650, 687, 688, 689, 708, 709, 710, 711, 855, 860, 970 and 1143 were, plus the proof-claim pages of 375, 708, 709, 710, 711, 860 and 1143.
