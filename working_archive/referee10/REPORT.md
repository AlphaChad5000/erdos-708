> Note by the coordinating session: the referee agent returned its report as text. The text below is that report,
> saved unchanged apart from this note. The scripts and logs in this folder are the referee's own.

# Referee report on Part C (Lemma 9.11, Λ, Theorem D, Lemmas 9.12, 9.13, Theorem E)

## Bottom line

I found no error: Theorem E is proved by the text as written. Every step of Part C, and of Lemmas 9.1, 9.2, 9.7, 9.8 as Part C uses them, checks by hand. Nothing in about 438,000 exhaustive (P, M) cases, about 111,000 Λ/U/z₂ instances and about 53,000 adversarial windows contradicts any statement. The only defects are cosmetic (listed below); none needs a mathematical repair.

## Verdicts

| Item | Verdict | Note |
|---|---|---|
| Lemma 9.1 | correct | Identity re-derived; holds for infinite P (E is a finite sum). |
| Lemma 9.2 | correct | E ≥ E₁ and ω − min(Ω,2) ≤ (ω−2)⁺ both hold; squares are harmless. |
| Lemma 9.7 | correct | A prime r < q divides b/(qp) iff r divides b; q² dividing b does no harm because q ∉ P_{<q}. Pairs with L_{qp} = 0 are allowed and contribute Z ≥ 0. |
| Lemma 9.8 | correct | 1 − t + (t−2)⁺ = 1, 0, −1; 0 ≤ E₁ ≤ \|Q\|. Q = ∅ is fine. |
| Lemma 9.11 | correct | Summed over all pairs it gives exactly z₂(M; P); pairs with L = 0 add nothing. |
| Definition of Λ | correct | Well founded; n_{q′} is the same inside P_{<q} as inside P; the smallest-q pairs contribute min(L, 0) = 0. |
| Theorem D | correct | See the four points below. |
| Lemma 9.12 | correct | D ↔ (q, p, D′) is a bijection; D′ = ∅ gives the first term; ⌊⌊M/qp⌋/∏D′⌋ = ⌊M/∏D⌋. Uses Λ ≥ 0, which is unstated but trivial. |
| Lemma 9.13 | correct | See the points below. |
| Theorem E | correct | Finite to infinite P and ω to Ω are both fine; Λ and U for infinite P are only implicitly defined (cosmetic). |

**Theorem D, the four points you asked about.**
- **Induction object:** J is exactly L = L_{qp} consecutive positive integers with 1 ≤ L ≤ M/6 < M, and Q = P_{<q} is finite, so the hypothesis applies. The z-quantities and Λ are all taken at length L.
- **"At least L consecutive positive integers":** right, since N(qp) ≥ ⌊M/(qp)⌋ and the quotients of consecutive multiples are consecutive.
- **Combining the bounds:** max(−z₁, z₀ − z₁ − (n_q + Λ)) = z₀ − z₁ − min(z₀, n_q + Λ) is right.
- **Lemma 9.11:** it gives exactly z₂(M; P), and the min-terms sum to exactly Λ(M; P).

**Lemma 9.13, the points you asked about.**
- **|V(D)| ≥ m_D:** holds in both cases. If L_D < r_D, every u ≤ L_D free of P_{<r_D} is free of P, so |V| ≥ z₀ ≥ m_D. If L_D ≥ r_D, V contains 1 and the n_{r_D} smaller primes of P, so |V| ≥ n_{r_D} + 1.
- **v divisible by a prime of D:** impossible, because all prime factors of v are below min D. So the primes of k that are ≥ min D are exactly D, each once.
- **Squares and v = 1:** squares in v are harmless; v = 1 is harmless.
- **Injectivity:** same size forces D′ = D. Different sizes differ by at least 2 (both even), so v would contain at least 2 primes of P, a contradiction.
- **Image:** k ≤ ∏D·L_D ≤ M and ω_P(k) ≥ |D| ≥ 2.

## Problems, in order of severity (all cosmetic)

1. **Λ and U for infinite P.** Theorem E says "For every set P of primes … ≥ z₂(M; P) − Λ(M; P) ≥ z₂(M; P) − U(M; P) ≥ 0", but the Definition says "a finite set P of primes". The proof's remark ("removing them changes neither … nor z₂, Λ, U") only implies the extension. Repair: say Λ(M; P) := Λ(M; P ∩ [1, M]), likewise U; both only involve primes ≤ M/2.
2. **Unstated Λ ≥ 0.** Lemma 9.12 uses "min(a, b + c) ≤ min(a, b) + c for c ≥ 0" with c = Λ(L_{qp}; P_{<q}). Add one word.
3. **References to 9.6.** "The induction of 9.6 loses…" and "The notation is that of 9.6" point to material not in the text. Nothing depends on it; Part B supplies all the notation.
4. **Wording.** The intro's "the total loss can be counted exactly: it is at most…" is loose. In the Setting, "x ≥ 0" should say integer.

Two observations, not problems:
- U < z₂ strictly whenever z₂ > 0: the product of the two smallest primes of P is never an image. So Δ ≥ 1 for every window as soon as two primes of P have product ≤ M. Confirmed: in 213,200 exhaustive cases, min Δ = 0 occurred only when z₂ = 0.
- Lemma 9.13 has no spare constant: for P = primes in (y, 2y] and M ≈ 4y², U/z₂ → 1 (0.951 at y = 700). U ≤ z₂ still held everywhere.

## Computations

All code is mine, written from the definitions, in `working_archive\referee10\` (scripts `ref_common.py`, `t1_brute.py`, `t1b_tight.py`, `t2_LU.py`, `t4_adv.py`, `t5_misc.py`, `t6_extra.py`, `t7_family.py`, `t8_big.py`; logs `log_*.txt`). I read nothing outside that folder. No violation of any statement appeared in any run.

**Exhaustive Δ(I; P) over every x mod ∏P** (438,228 (P, M) cases, 0 violations of Theorem D or E):

| Run | Sets | M | Cases |
|---|---|---|---|
| All subsets of primes ≤ 29 with ∏P ≤ 10⁵ | 533 | every M in 1..400 (so primes above M occur) | 213,200 |
| Subsets of primes ≤ 31, 10⁵ < ∏P ≤ 4·10⁶ | 679, two seeds | up to 2,999 | 81,480 |
| Random sets of 2–6 primes ≤ 400, with and without 2, ∏P ≤ 3·10⁷ | 5,430 | at pair products ×{1,2,3,5} ± 1 and random, up to 20,000 | 143,184 |
| Long windows, ∏P up to 3.7·10⁷ | 13 | up to 49,997 | 364 |

- The Theorem D bound is sharp. Among the 126,646 cases with Λ > 0 in the first run, min_x Δ equals z₂ − Λ exactly in 32,230. Example: P = {2,3,5}, M = 15 gives min Δ = 3 = 4 − 1.
- The sieve form ("every window of length L has ≥ z₀ − |Q| − Λ integers free of Q") was checked over all windows in 263,220 (Q, L) cases: 0 violations, equality in 42,065.
- The worst exhaustive ω-ratio, min_x Σ_I(ω−1)⁺ / Σ_{k≤M}(ω−2)⁺ over 497,570 cases with positive denominator, is 3.63 (P = {2,…,17}, M = 396: 225 against 62).

**Λ by recursion, U by direct enumeration of D, z₂ by sieve, injection built explicitly** (about 111,500 instances, about 86 million sets D, about 101 million images):
- Λ ≤ U ≤ z₂ in every instance; |V(D)| ≥ m_D for every D (minimum slack 0); all images distinct, ≤ M, with ω_P ≥ 2; image count equals U.
- Coverage: 13 structured families for every M ≤ 1500 and a grid to 20,000; 14 families at 11 values of M up to 10⁶ with up to 78,498 primes; 22,346 random sets with M ≤ 2·10⁵; 53,962 hill-climbing instances.
- Two very large instances: P = primes ≤ 47 at M = 111,547,669 (|D| up to 8; Λ = 5,930, U = 6,076, z₂ = 58,465,610), and P = primes ≤ 200 at M = 3·10⁷.
- The fast code agrees with a slow definitional implementation on 4,000 instances.
- On 5,000 instances, U by the recursion in the proof of 9.12 equals U by enumeration, and the full map on all of V(D) is injective. Λ < U strictly in 151 of them.
- Largest ratios: U/z₂ = Λ/z₂ = 0.951 (primes in (700, 1400], M = 980,003); 0.912 in random search; 0.715 by hill-climbing. For all primes at M = 10⁶: Λ/z₂ = 0.228, U/z₂ = 0.249.

**Direct adversarial test of the Ω-version (H_2[P])**, independent of the proof (about 53,600 windows, 0 violations):
- Method: coordinate descent on the residues of x mod p, with optimal lifts mod p^j; x reconstructed by CRT (up to 663,660 bits); right side recomputed from x. For about 35,000 windows with M ≤ 3000 it was also recomputed by trial division of the actual integers. Lemma 9.1's identity, Lemma 9.2 and the Theorem D bound were checked on every window found.
- Bands without 2, 3, 5 and with Σ1/p from 0.84 to 1.60: (7,900], (7,2000], (7,5000], (7,20000], (7,30000], (7,60000], (7,230000] (20,433 primes), (10,1500], (13,3000], (11,800], (20,4000], (30,10000], (11,100000]. M ran from b up to 10⁶, and 3·10⁶ and 10⁷ for three bands.
- Smallest right/left ratio in these bands: 2.80. Overall smallest (dense sets containing 2): 1.55.
- The search is a real adversary at moderate size: it attains the Theorem D bound exactly in 1,211 of 6,538 instances with z₂ > 0, and gets within 3% for primes ≤ 300 at M = 10⁶.
- Windows containing a common multiple B at every position c: 50,985 (P, M) cases with M up to 2·10⁶, minimum ratio 1.53.
- Ω-version brute force over every x < 1.2·10⁷ for 20 small sets and 155 values of M: 3,100 cases, 0 violations, equality in 177.
- Lemmas 9.1, 9.2, 9.7, 9.8, 9.11 and the Theorem D/E chain by trial division on 6,000 random (P, M, x) with x up to 10¹⁵: 0 failures.
- Corollary 9.1 side check: S₂ ≥ S₀ for P = {2,3,5} and all 4 ≤ M ≤ 60,000; the count 412 per 900 is right; the stated bounds suffice from M ≥ 2198.

## What I did not check

- Anything outside the text: "9.6", "Chen's repository", how (H_2[P]) feeds the wider argument, and whether "hinge inequality with threshold 2 for 0/1 weights" in the rest of the paper is exactly (H_2[P]) as defined in Part A.
- Exhaustive minima only for ∏P ≤ 3.7·10⁷. Beyond that the windows come from a heuristic that does not certify a minimum. At M = 3·10⁶ and 10⁷ the search was shallow (2 sweeps) and did not beat the trivial window x = 0.
- M up to b³ for the bands with Σ1/p ≥ 1 (b ≥ 900 means b³ ≥ 7·10⁸); the largest M there was 10⁷. Only the short bands (7,100] and (7,300] came near b³.
- No formal machine verification; the hand check is mine alone.

Process note: for under a minute I had 7 processes running instead of 6 (a miscount). No run exceeded about 7 minutes, and none of my Python processes is running now; the blender-mcp ones were not touched.
