# Erdős Problem #709: the small values of f(n)

*11 November 2026. Produced with an AI system (Claude). Not checked by a human. Every
example below was verified by direct arithmetic; the proofs are short and written out in full.*

*Update of 12 November 2026: **f(8) = f(9) = 3**, from an exact computation of h(7) and h(8) (section "f(8) = f(9) = 3" below). Found by an AI scout (`../applications_survey/`) and confirmed by an independent AI referee with its own methods (`referee_h/REPORT.txt`). That referee also checked the f(6) ≥ 3 construction, the Hall argument and monotonicity, so those parts have now had one AI referee pass as well. The proof of f(n) ≤ 2 for n ≤ 5 has not been refereed.*

## The problem

f(n) is the least c such that for every set A of n distinct integers ≥ 2, every block of at least
c·max(A) consecutive integers contains distinct x_a with a | x_a for each a ∈ A
(erdosproblems.com/709; Erdős–Surányi 1959, §10). Known: (log n)/(log log n) ≪ f(n) ≪ √n on the problem
page; Chen–Korsky (forum, Sept. 2026, from arXiv 2607.26450) improve this to
exp((log 2/2 − o(1)) log n / log log n) ≤ f(n) ≤ n^{1/3+o(1)}. The 1959 paper notes f(n) ≥ 2 and f(n) ≤ n
and proves the two bounds; it gives no exact values. Neither the problem page nor its three forum
comments (read 11 Nov 2026) list exact small values.

## Results

| n | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| f(n) | 1 | 2 | 2 | 2 | 2 | **3** | **3** | **3** | **3** | ≥ 3 (this method stops here) |

**The first jump is at n = 6.** Smallest examples of a failure in a block longer than 2·max:

* S = {14, 16, 17, 18, 19, 20}, block 790,371 … 790,411 (41 = 2·20 + 1 numbers). The multiples of S in it
  are only 790,380 (÷20, 18), 790,381 (÷19, 17), 790,384 (÷16, 14), 790,398 (÷18, 17, 14) and
  790,400 (÷20, 19, 16): six numbers, five places.
* S = {51, 52, 53, 57, 58, 59} fails in a block of 152 = 2.58·59 consecutive integers.

## Proofs

Write M = max(A) and W for a block of L consecutive integers. If W has no system of distinct multiples,
Hall's theorem gives a set S ⊆ A whose multiples in W occupy a set U with |U| < |S|; taking S minimal,
|U| = |S| − 1, and every multiple in W of every a ∈ S lies in U. Consecutive multiples of a differ by a.

**f(n) ≥ 2 (n ≥ 2).** For A ⊇ {a, a+1}, the 2a − 1 integers centred on a common multiple of a and a + 1
contain one multiple of each, the same one. So f(n) ≥ (2a − 1)/(a + 1) for every a.

**f(n) ≤ 2 for n ≤ 5.** Let L ≥ 2M. Then every a ∈ S has ≥ 2 multiples in W, all in U, so a is a
difference of two elements of U.
* |S| ≤ 3: |U| ≤ 2 has at most 1 difference.
* |S| = 4: |U| = 3 has at most 3 differences.
* |S| = 5, |U| = 4. A multiple pair {p, p + a} of a with exactly two multiples has p ≤ a ≤ M and
  p + a ≥ L + 1 − a ≥ M + 1, so it joins a point ≤ M to a point > M; with 4 points there are at most 4
  such pairs. So some a has ≥ 3 multiples, i.e. U ⊇ {p, p + a, p + 2a} with p ≤ a. If 2a ∈ S then
  M ≥ 2a, L ≥ 4a and p + 3a ≤ 4a ≤ L is a fourth multiple, so U is a 4-term AP and has only the 3
  differences a, 2a, 3a. If 2a ∉ S, the differences of U = {p, p+a, p+2a, q} other than 2a are a and the
  three differences involving q: at most 4. Either way |S| ≤ 4, a contradiction.

**f(6) ≥ 3.** Take t ≡ 51 (mod 840), l = (t − 2, t − 1, t), r = (2t, 2t + 6),
S = {r_j − l_i} = {t, t+1, t+2, t+6, t+7, t+8}, and the block of offsets 1 … 3t − 1. Each a = r_j − l_i
has exactly the two multiples at offsets l_i and r_j (l_i − a ≤ 0 and r_j + a ≥ 3t), so six numbers
share the five places l₁, l₂, l₃, r₁, r₂. Such a block exists iff the congruences x ≡ −l_i (mod r_j − l_i)
are compatible, i.e. gcd(r_j − l_i, r_j′ − l_i′) | l_i − l_i′ for all pairs; each condition depends only on
t modulo a number ≤ 8, so on t mod 840, and it holds for t = 51 (checked for 200 values of t in this class,
six verified directly by building the block). Ratio (3t − 1)/(t + 8) → 3.

**f(7) ≤ 3.** Let L ≥ 3M. Every a ∈ S has ≥ 3 multiples in W, so U contains a 3-term AP with common
difference a, and distinct a give distinct differences. A violator with |S| ≤ 7 has |U| = k ≤ 6 and would
need k + 1 such differences. Lemma B rules this out.

**Lemma B.** Let h(k) be the largest number of distinct common differences of 3-term APs inside a set
of k integers. Then h(3) ≤ 1, h(4) ≤ 2, h(5) ≤ 4, h(6) ≤ 6.
*Proof.* Translating and halving does not change h, so assume U has both parities: e even and o odd
points. A 3-AP (p, p+d, p+2d) has outer pair {p, p+2d} of equal parity whose midpoint is in U; different
d give different outer pairs. So h(U) ≤ #{same-parity pairs with midpoint in U}. Consecutive points of
one parity class have their midpoint strictly between them, so only in the other class. Pairs in one class
with midpoint in that class are 3-APs of that class (at most h(size) distinct lengths); pairs symmetric
about one point of the other class are disjoint (at most ⌊size/2⌋).
* k = 4: (1,3): ≤ h(3) + 1 = 2; (2,2): 1 + 1 = 2.
* k = 5: (1,4): ≤ h(4) + 2 = 4; (2,3): ≤ 1 + 3 = 4.
* k = 6: (1,5): ≤ h(5) + 2 = 6; (3,3): ≤ 3 + 3 = 6; (2,4): the evens give 1 pair, and of the 6 odd pairs
  the 3 consecutive ones each need one of the 2 evens in their gap, so at most 5: total 6. ∎

(Computer check: the true maxima are 1, 2, 3, 4 for k = 3, 4, 5, 6 over all sets inside [0, 60], and 6
for k = 7 inside [0, 30]. If h(7) ≤ 7 in general, the same argument gives f(8) = 3.)

Since f is nondecreasing (add a small element), f(6) = f(7) = 3.

## f(8) = f(9) = 3 (added 12 November 2026)

By the argument for f(7) ≤ 3, f(n) ≤ 3 whenever h(k) ≤ k for every k ≤ n − 1. The exact values are

| k | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|
| h(k) | 1 | 2 | 3 | 4 | **6** | **8** | **10** |

with witnesses {0, 1, 2, 4, 7, 8, 14} for k = 7 (differences 1, 2, 3, 4, 6, 7) and {0, 4, 8, 16, 28, 30, 32, 56} for k = 8 (differences 2, 4, 8, 12, 16, 24, 26, 28). So h(k) ≤ k for every k ≤ 8, which gives f(9) ≤ 3. With f(6) ≥ 3 and monotonicity, **f(8) = f(9) = 3**.

*How h(7) and h(8) were computed.* A set of index triples (i, j, l), each meaning x_i + x_l = 2x_j for sorted points x₀ < … < x_{k−1}, is realisable with distinct differences iff its solution space meets the open cone x₀ < … < x_{k−1} and no two difference functionals x_j − x_i coincide on that space. Realisability passes to subsets, so an exhaustive search over growing systems settles h(k). This was done three independent ways:

* by the scout, with Fourier–Motzkin elimination (`../applications_survey/h3ap.py`, logs `h3ap_k7.log`, `h3ap_k8.log`);
* by the referee, with a depth-first search maintaining the extreme rays exactly (`referee_h/hsearch.py`);
* by the referee again, with a level-by-level enumeration sharing no code, using its own exact simplex (`referee_h/method_b.py`).

In the last of these, every one of the 155,373 decisions for k = 8 carries an integer certificate that was re-checked: an explicit integer point for each accepted system, and an explicit linear combination for each rejected one (`referee_h/cert_b.py`, `cert_b_k8.log`; no bad certificate). The two referee methods agree on the number of realisable systems at every size for every k ≤ 8. A brute force over all 7- and 8-point subsets of [0, 40] containing 0 found nothing beyond 6 and 8. Negative controls (dropping distinctness or strict order) do enlarge the families, so the search is not blind to larger systems.

*The method stops at n = 10.* The 9-point set {0, 2, 4, 8, 9, 14, 16, 18, 28} has 10 distinct 3-AP differences (2, 4, 5, 6, 7, 8, 9, 10, 12, 14). So h(9) ≥ 10 > 9, and the argument above cannot give f(10) ≤ 3. (The upper bound h(9) ≤ 10 rests on one search and is not needed.)

*Context.* h(k) is the extremal function of Erdős Problem #1097 (how many distinct common differences can 3-term progressions in a set of k integers have); its asymptotic exponent is known only to lie between about 1.779 and 11/6. Neither that problem's page nor OEIS lists the small values 1, 2, 3, 4, 6, 8, 10 (k = 3, …, 9); the referee's OEIS searches found no entry. The pages of #709 and #1097 and their forums list no exact small values of f or h (read 12 November 2026).

*Caution for anyone redoing this.* The referee found that sympy 1.14.0's exact simplex (`sympy.solvers.simplex`) returns infeasible points on these cone problems. Neither the scout's program nor the referee's decisions used it.

## Files

| File | What it does |
|---|---|
| `p709.py` | `exh3 N`: L*(A) for every 3-set by brute force (checks L* − 1 = max(2b − 1, c − 1); all 286 sets with max ≤ 14). `search`: early hill-climbing search (found nothing for L ≤ 40). |
| `p709_range.py` | Blocks of length 2M + 1 without distinct multiples of 2 … M; found the first examples (8 numbers in [46, 64], block of 135). |
| `p709_small.py` | Exhaustive search for violators of a given size via offsets and CRT (`--relaxed` drops CRT). Size 5: none (relaxed, M ≤ 60), as proved. Size 6: first at M = 20; best with L ≤ 2M + 13: 77/32 at M = 32. |
| `p709_f6.py` | `A`: the family above, verified at t = 60,051 and 6,000,051 (ratios 2.9996, 2.999996). These two values are ≡ 411 and 771 (mod 840), not ≡ 51 as the proof above says; both classes are compatible, so the check is still valid (found by the referee, 12 November 2026). `B N`: Lemma B by enumeration. |
| `referee_h/` | The independent referee of h(7), h(8) and f(8) = f(9) = 3: `REPORT.txt`, the three methods, the certificates, the controls, and `check_709.py` (the f(6) construction on actual integers). |
| `../applications_survey/h3ap.py` | The scout's original computation of h(k) (logs in that folder). |
