# restricted_M: the narrow form of (M) that Erdős's question needs is also false, and the shortfall is not small

*13 November 2026. Results 1 and 2 are exact computations. Result 3 extrapolates with a model: it has been checked against exact values but proves nothing. Referee 17 (independent code) was asked to check all three; its verdict is in the last section. None of this has been checked by a human.*

## The question

Theorem R uses the hinge inequality only for the elements of A whose prime factors are all below Y ≈ 2n. Only these terms are needed:

  Σ_{a ∈ S_A} (w(a) − 2)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺.

Here S_A = {a ∈ A : P⁺(a) < Y}.

Theorem G restricted to A would prove this from a narrow form of (M), here called the **restricted (M) at size n**:

* For each group (p, j), only the sources coming from A have to be placed:

  T_{p,j} = {a/p^j : a ∈ S_A, p^j | a, P⁺(a/p^j) ≥ p}.

* There are at most n such sources.
* The window has L = ⌊M/p^j⌋ consecutive elements of I/p^j.
* One may assume 2n < M = max A < 8n³.

A shortfall of D unplaceable sources costs at most D in that inequality, since each lost term is at most z_p ≤ 1. So for Erdős's (2 + o(1))n it would be enough if the shortfall were always o(n).

## Result 1 (exact): the restricted (M) is false

The violating up-set of a certified counterexample can be turned into a set A.

* Take any H + 1 of the violating sources u. They all have neighbours only among the H hosts, so Hall's condition fails for them.
* Put A = {p·u} ∪ {p·L}.
* Then n = H + 2, M = max A = pL, and I is the window of pL integers with I/p = the centred window.
* Every source has the form u = m·r with r a prime below t < Y, so P⁺(a) < Y.
* L itself is smooth (10¹⁹ = 2¹⁹5¹⁹ and 3·10¹⁸ = 2¹⁸·3·5¹⁸), so it is not a source.

| p | L | t | hosts H | sources S | n = H + 2 | M = pL | 8n³ |
|---|---|---|---|---|---|---|---|
| 101 | 10¹⁹ | 1212 | 145,768,280,312 | 145,890,520,903 | 145,768,280,314 | 1.01·10²¹ | 2.5·10³⁴ |
| 113 | 3·10¹⁸ | 1356 | 214,744,268,486 | 214,941,171,975 | 214,744,268,488 | 3.39·10²⁰ | 7.9·10³⁴ |

* The p = 101 row is new; it is `certify_101_1e19.log`, with two prime splits agreeing exactly. It is also a new counterexample to (M) itself, at a smaller prime than 113.
* The p = 113 row is the certificate in `../settle_M/`.

In both rows 2n < M < 8n³ by a wide margin. So the restricted (M) fails at n ≈ 1.46·10¹¹. The restriction to "at most n sources" does not help, because the bound M < 8n³ is very loose here: L may be as large as 8n³/p, far beyond where the violation starts.

In Theorem G, Step 3 for the group (p, 1) is an inequality between weighted sums, not just a matching statement. Take the weights z_q = log q / log(X + ½) for q < p, a tiny z_p = ε, and 0 above p. Then Step 3 reads ε·H ≥ ε·S up to a negligible error, so its exact, loss-free form is false too.

**But only by a hair (repair from referee 17).** For weights in this direction, the per-group weighted inequality loses at most about 0.1% of n on this family, for any set A:
* 3·10⁻⁶ of n at the certified case at 3·10¹⁸;
* at most 9.3·10⁻⁴ of n at the large cases of Result 3, against a Hall shortfall of up to 0.83n.

This is because Step 3 needs the Hall condition only averaged over a range of thresholds, and the deficient range is short. So per-group weighted arguments that allow a loss of o(n) are **not** ruled out. Only per-group injections, i.e. Hall conditions, are. The hinge inequality itself is not affected: for these weights its left side is 0.

## Result 2 (exact): the share that cannot be placed, where it can be computed

| p | L | unplaceable share (S − H)/S |
|---|---|---|
| 101 | 10¹⁹ | 0.084% |
| 113 | 3·10¹⁸ | 0.092% |
| 113 | 10¹⁹ | 0.57% |
| 151 | 10¹⁹ | 0.90% |

Exact counting stops at 1.8·10¹⁹, the 64-bit limit.

## Result 3 (model, heuristic): the share grows toward 100% within the allowed range

**The model** (`ht_model.py`) is the saddle-point formula of Hildebrand and Tenenbaum for Ψ(x):

  Ψ(x) ≈ x^α ζ(α) / (α √(2π φ₂(α))),

where α solves Σ_{q<p} log q / (q^α − 1) = log x. It is put into the exact formulas for S and H.

**Validation.**
* `validate_model.py`: it reproduces all 24 exact profiles in `settle_M/` (p = 61, 83, 113 and 151; L from 10¹⁴ to 10¹⁹; every t) to within 0.0001 in E/A.
* Out of sample, the prediction for p = 101, L = 10¹⁹ was written down before the exact run: E/A 1.005561 against 1.005549 exact, and share 0.0840% against 0.0838% exact.

**Extrapolation** (`extrapolate.py`, `sweep.py`, `sweep_bigp.log`). For each p the table takes the largest L in the scan that is still allowed, meaning S ≥ (pL/8)^{1/3} so that M < 8n³ with n ≈ S. The share is maximised over t = τp.

| p | L | n ≈ S | unplaceable share |
|---|---|---|---|
| 113 | 10⁶⁰ | 3·10²⁰ | 15.5% |
| 151 | 10⁶⁰ | 1·10²² | 18.4% |
| 307 | 10⁸⁰ | 9·10³⁰ | 29.8% |
| 1009 | 10²⁰⁰ | 6·10⁶⁹ | 54.0% |
| 3001 | 10³⁰⁰ | 3·10¹¹⁵ | 66.9% |
| 10007 | 10⁸⁰⁰ | 1·10²⁸¹ | 82.8% |
| 30011 | 10¹²⁰⁰ | 5·10⁴⁵⁷ | 87.8% |

For a fixed p the share eventually stops mattering, because (pL/8)^{1/3} overtakes S. Larger p keep pushing the share up.

**Lower bounds that use no model (referee 17, `referee17/lattice_cert.log`).** The referee counted Ψ as lattice points, rounding log q down and up to get two-sided bounds. That gives frac ≥ 0.1554 (p = 113, L = 10⁶⁰), 0.2993 (307, 10⁸⁰), 0.5405 (1009, 10²⁰⁰) and 0.8226 (10007, 10⁸⁰⁰). The instance condition holds in all four, though only by a factor 1.23 for p = 113. These bounds rely on the referee's dynamic programme, which reproduced the exact values at 3·10¹⁸.

These four cases have α ≈ 0.16–0.23, below 1/3. An infinite family needs α ≥ 1/3. There the model gives the following best shares (referee 17, `referee17/heuristic_alpha.log`):

| p | best share at α = 1/3 |
|---|---|
| 113 | 1.6% |
| 307 | 15% |
| 1009 | 35% |
| 10007 | 72% |
| 100003 | 91% |

All of these instances are allowed with room to spare.

**Why it goes to 100% (heuristic).** Take t ≈ 2p and hold α = α(L, p) at a fixed value ≥ 1/3 while p → ∞.
* The sources number about Ψ(L) Σ_{p≤r<2p} (r^{−α} − (2p)^{−α}). By the prime number theorem this is about Ψ(L) · p^{1−α}/log p.
* The hosts in the centred window number only about 2Ψ(L)(2^{−α} − (2p)^{−α}) = O(Ψ(L)). A host N ± i with smooth part above L/(2p) and |i| ≤ L/2 must have |i| itself smooth.
* So H/S → 0.
* Ψ(L) ≥ L^α ≥ L^{1/3}, so the instance is allowed.

Referee 17 sharpened this. At t = 2p every prime term of H vanishes, so H ≤ 2Ψ(L) + 1 with no estimate needed. A proof needs:
* the elementary exact formulas;
* a uniform local estimate Ψ(x/d) = d^{−α}Ψ(x)(1 + O(1/u)) for d ≤ 2p (from Hildebrand–Tenenbaum 1986; to be checked against the source);
* Chebyshev's bound for the primes in [p, 3p/2];
* a lower bound for Ψ(L) giving the instance condition when α ≥ 1/3.

It is short and standard, but it has not been written out.

**Smallest violations in this family** (`onset.py`, `onset.log`). By the model, the centred up-set first violates Hall's condition as follows:
* For every prime 41 ≤ p ≤ 257, at some L. Examples: p = 41 at L ≈ 10⁵³, p = 47 at about 7·10³¹, p = 101 at about 7.7·10¹⁸, p = 113 at about 2.4·10¹⁸, p = 163 at about 1.0·10¹⁸.
* For p = 29, 31 and 37 it found no violation up to L = 10⁸⁰.
* The fewest sources at the onset are about 1.1·10¹¹, at p = 79 to 83 near L ≈ 10²⁰. That is outside 64-bit range, so it has not been computed exactly. The smallest exact one is p = 101, with n ≈ 1.46·10¹¹.

## What it means

* **Closed:** proving Erdős's bound through per-group injections, i.e. the restricted (M) or any per-group Hall condition. This holds even restricted to the sources that come from A. If the model is right (and it is certified at four large cases), it also holds when a total shortfall of o(n) is allowed.
* **Not closed (repair from referee 17):** Theorem G's per-group **weighted** inequalities with a small loss. In the exact, loss-free form they fail, but on this family they lose at most about 0.1% of n. A per-group weighted inequality with total loss o(n) would still give (2 + o(1))n. That is now the sharpest open target on this route.
* **Not affected:**
  * the hinge inequality (H_2);
  * Erdős's question;
  * Theorems H/H′, Lemma 9.24, Proposition 9.25, Theorem E, the n ≤ 24 proof, Theorem R, and the #709 results.
* **What is left for (H_2):** either a per-group weighted inequality with total loss o(n), or an argument that trades between groups. The natural next test is the worst loss of the per-group weighted inequality over **all** weight directions, not just the one above, on centred and other hostile windows. This has not been run.

## Files

* `ht_model.py`: the model.
* `validate_model.py`: comparison with the exact profiles.
* `extrapolate.py`, `sweep.py`, `sweep_bigp.log`: the extrapolation.
* `onset.py`, `onset.log`: the onset scan.
* `certify_101_1e19.log`: the exact p = 101 certificate, with the prediction written first. Run with `../settle_M/certify.py 101 1e19 1212 11 12`.
* `referee17/`: the referee's code and report.

## Referee 17

The full report is in `referee17/REPORT.md` (saved by the coordinating session from the text the referee returned). The referee wrote all of its own code.

| Claim | Verdict | What the referee did |
|---|---|---|
| 1. The restricted (M) is false | **Confirmed** | Reproduced S, H and A at p = 113, L = 3·10¹⁸ exactly with its own counter. Checked the formulas against brute force on actual integers. Checked every constraint of the set A. |
| 2. The model is accurate | **Confirmed** | 160 comparisons with exact values (E/A within 8.4·10⁻⁵), and a separate lattice-point count beyond 64 bits (frac within about 10⁻⁷). |
| 3. The shares at the four large cases | **Confirmed** | Model-free lower bounds, listed above. |
| 4. Share → 100%, and what it closes | **Confirmed with repairs** | The heuristic is sound but not written as a proof. The four cases lie below α = 1/3. The conclusion was too strong: per-group *weighted* inequalities lose only about 0.1% of n here, so only per-group *injections* are closed. |

The repairs are applied above, in the note, in HANDOFF.md, in the forum draft and on the map.
