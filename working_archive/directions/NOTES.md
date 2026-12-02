# directions: the per-group weighted loss in every weight direction

*13 November 2026. Started by a session that did not edit HANDOFF.md, the note or `restricted_M/` (another session was keeping those at the same time). Computed, not refereed, not checked by a human. Stopped at the user's request before the L = 10⁶⁰ scan was redone; see "Status when stopped" at the end.*

## The question

Referee 17 (`../restricted_M/referee17/REPORT.md`) found the following. The exact per-group inequality of Theorem G, Step 3, fails. But in one weight direction, z_q ∝ log q on the primes below p, it loses at most about 0.1% of n. So per-group weighted arguments with a total loss of o(n) are not ruled out. HANDOFF.md names the next test: the worst loss over **all** weight directions, not just the log one.

## Set-up (as in `dirlib.py`)

* Group (p, 1), window length L, centred window J = N + [−a, a′] with N divisible by q^e > L for every prime q < p. Off-centre splits a = θ(L − 1) are also tried.
* Weight on the primes below p: z_q = λ·(A log q + B c_q) ≥ 0, with c_q small integers (a "pattern"), A, B ≥ 0. Every direction of this form is covered for each pattern: log (B = 0), pure 0/1 or integer weights (A = 0), and everything in between, including down-weighting chosen primes to 0.
* For a threshold t put U_t = {p-smooth m : A log m + B v(m) > t}, with v(m) = Σ c_q v_q(m).
  * sources S(t) = Σ_{m ∈ U_t, m ≤ L} (Φ(L/m) − 1);
  * hosts H(t) = 1 + Σ_{m ∈ U_t} (Φ(a/m) + Φ(a′/m)).
  * Φ(y) is the number of p-rough integers ≤ y.
* Step 3 for this group, with the sources restricted to a set T of n of them (worst case: the n largest), is λ ∫_{t1}^{t2} [H(t) − min(S(t), n)] dt ≥ 0, where t2 = 1/λ and t1 = (1 − z_p)/λ.
* **Loss** = (1/t2) ∫_{t1}^{t2} [min(S(t), n) − H(t)] dt, maximised over 0 ≤ t1 < t2 (z_p ∈ (0, 1]), t2 ≥ max_q (A log q + B c_q) (all z_q ≤ 1), and n ≥ (pL/8)^{1/3} (so that M = pL < 8n³ is possible).
  * Reported as **loss/n** (referee 17's normalisation).
  * Also as **ρ** = loss / (the group's source weight over the same range).
  * z_p = (t2 − t1)/t2 is the relative width of the threshold range used.
* This is the group (p, 1). The groups (p, j) with j ≥ 2 give the same form with λ ≤ 1/t2, so they cannot do better at the same L.

## Counting

* The p-smooth m ≤ L are counted by a 2-D lattice dynamic programme over (log m rounded to a step δ, v(m)). This is referee 17's method with one more coordinate.
* Φ is exact up to 10⁷ (sieve). Above that it is computed exactly by Legendre's formula, on a grid in log x, and interpolated in Φ(x)/x.

## Checks (`validate.py`)

* **hist:** the 2-D histogram equals a direct enumeration of the smooth numbers, bin by bin (three cases, maximum difference 0).
* **brute:** S(t) and H(t) for half-space up-sets in six non-log directions (p = 13, 23, 29; L up to 6,001; splits 0.5 and 0.4) against brute force on the actual integers of CRT-built windows. S agrees exactly. H agrees to within 1 or 2 out of 50 to 5,900. The ±1 comes from hosts exactly at the end of a half-window (a/m an integer), which a binned log m cannot resolve. It does not matter at large L.
* **phi:** the Legendre count equals the sieve below 10⁷. The interpolation is within 0.005·√x of the exact value at 300 random points up to 10¹⁹ (relative 10⁻⁵ at worst).
* **cert:** the size up-set at p = 113, L = 3·10¹⁸, X = ⌊L/1356⌋ against the certified exact counts:

  | δ | S rel. error | H rel. error | deficiency S − H, rel. error |
  |---|---|---|---|
  | 10⁻⁴ | 1.2·10⁻⁴ | 1.2·10⁻⁴ | −0.45% |
  | 3·10⁻⁵ | 2.0·10⁻⁵ | 1.9·10⁻⁵ | +0.05% |
  | 10⁻⁵ | −4.7·10⁻⁷ | −6.5·10⁻⁷ | +0.02% |

## Is loss/n the right normalisation? (reasoning, not a proof)

What Erdős's question needs is the **sum** of the losses over all groups (p, j) to be o(n), for one set A and one weight z. A small loss in each group, measured against that group's own sources, is necessary but not obviously sufficient: one element of A is a source in several groups.

**The first bump.** Write u = a/p^j = m·k, with m the p-smooth part and k the rough part. The deficiency share (S − H)/S is substantial only when x = L/m lies in a band just above p: about p ≤ x ≤ 50p for p = 113, the "first bump". There k ≤ x < p², so k is a single prime r. For a larger x the elements bring hosts at nearly the same rate as sources. Their share is at most a few per cent near x ≈ 10p² ("second bump", where k is a product of two primes), and it is tiny beyond that.

**Each element of A is a first-bump source in at most one group.** Suppose a = p^j·m·r with m p-smooth and r a prime ≥ p.
* For a group (p′, j′) with p′ < p: the rough part of a/p′^{j′} contains p^j·r ≥ p² > 50p′. So a is not a first-bump source there.
* For p′ > p: p′ divides a only if p′ = r, and a/r = p^j·m has largest prime p < r. So a is not a source there at all.
* For p′ = p and j′ ≠ j: the rough part contains p·r ≥ p² (if j′ < j), or p^{j′} does not divide a (if j′ > j, r ≠ p), or a/p^{j′} is smooth (if r = p).

So the first-bump sources of the different groups are disjoint subsets of A. Their losses add up to at most (max over groups of loss/n) × n, and the second-bump terms add at most a few per cent of the same order. Referee 17's normalisation by n is therefore the right one, up to a small factor. This is a heuristic accounting: in the worst case for one group, the n sources need not all be first-bump sources, and that has not been bounded.

**ρ is not small.** Measured against the group's own source weight, the loss ρ is close to the deficiency share itself. Examples: 0.4% at p = 113, L = 10¹⁹, and of the order of 10% when the share is 15%. loss/n is small only because the threshold range that can be used is narrow: z_p = (t2 − t1)/t2 is about 0.016 here. That narrowness is what has to persist for every weight direction.

## Results

### p = 113, L = 10¹⁹ (δ = 10⁻⁴; `fixed_113_1e19.log`, `profile.py`)

* **Coverage.** 14 coefficient patterns, each with 41 angles from pure log (θ = 0) to pure integer weight (θ = π/2) where admissible, and 4 window splits (0.5, 0.45, 0.4, 0.3):
  * all primes +1 (log toward Ω);
  * small (≤ 13), middle (17–47) or large (≥ 53) primes +1, or −1 (down-weighting them, up to weight 0 for the smallest);
  * the prime 2 alone ±1;
  * the top five primes ±1;
  * alternating ±1;
  * large primes +2.
* **The worst direction is the log direction, for every pattern and every split.**
  * Largest loss/n: **5.0·10⁻⁵**, centred window, with z_p = 0.016 and ρ = 0.4%.
  * Largest deficiency share: 0.57%, the exact value of `restricted_M`.
  * The largest loss/n of any direction with θ > 0 is 2.6·10⁻⁵.
* **Profiles** (loss/n against θ, for three patterns). The curve is flat to within 1% up to θ = 0.01 (grid noise). It then falls steadily, is about 3·10⁻⁵ by θ ≈ 0.2, and is exactly 0 from θ ≈ 0.75–0.9 on: no half-space up-set in those directions is deficient at all.
* **Off-centre windows** (splits 0.45, 0.4, 0.3) are all below the centred one.
* **Random local search** (`climb_113_1e19_s11.log`): 40 random patterns c_q ∈ {−1, 0, 1, 2}, each with 21 angles, centred window. None beat the log direction (best 5.01·10⁻⁵).
* **Caveat on the maximiser.** These numbers come from the first version of `worst_loss`, which used a running total of the integrand. At L = 10¹⁹ its rounding error is about 10⁴, against gains of about 10⁹, so the numbers should stand. They were not re-run with the corrected version (see "Status when stopped").

### Side result: a second deficient range for (M) itself (`zones.py`, `sizecurve.py`, `direct_size.py`)

The certified counterexamples used size up-sets {m > X} with L/X < p², where every rough cofactor is 1 or a prime. Breaking the deficiency down by x = L/m (p = 113, L = 10¹⁹, centred window) gives this per zone (net = sources − hosts, as a share of the zone's sources):

| zone of x | net share | |
|---|---|---|
| [2, p) | (no sources; −2 per element) | |
| [p, 3p) | +0.69 | first bump |
| [3p, 10p) | +0.15 | first bump |
| [10p, 50p) | −0.037 | |
| [50p, p²) | −0.068 | |
| [p², 5p²) | −0.029 | |
| [5p², p³) | **+0.0075** | second bump: cofactor a product of two primes ≥ p |
| [p³, p⁴) | −0.0004 | |
| beyond | about 10⁻⁶ and less | |

The second bump is small as a share, but it has far more sources. The size up-sets with **L/X between about 8·10⁵ and 8.5·10⁶** (around p³) are deficient:
* the largest shortfall is S − H ≈ 5.2·10¹⁰ at L/X ≈ 2.4·10⁶ (share 0.13%);
* the certified one, at L/X = 1356, is 1.9·10⁹.

Both δ = 10⁻⁴ and 10⁻⁵ agree to 4 digits, and all Φ values used there are exact (sieve).

**(M) fails at smaller primes through the second bump.** L = 10¹⁹, centred window, size up-set:

| p | first range (L/X < p²) | second range |
|---|---|---|
| 41 | holds | holds (no deficiency up to L/X = p⁴) |
| 61 | holds (share of allowance 0.854) | **fails**: S − H ≈ 3.2·10⁸ at L/X ≈ 3.6·10⁵ (δ = 10⁻⁴ and 10⁻⁵ agree to 3 digits) |
| 83 | holds (0.962) | **fails**: S − H ≈ 5.7·10⁹ at L/X ≈ 7.2·10⁵ |

Status: these are engine values, not exact certificates.
* The engine matches the certified counts (p = 113, 3·10¹⁸).
* It matches a direct count over every integer up to 3·10⁷ for p = 23, with L/X from 2p to p⁴ (frac agrees to about 10⁻⁵).
* An exact certificate needs the settle_M meet-in-the-middle counter extended to cofactors that are products of two primes ≥ p. That has not been done.

The onset scan in `restricted_M/` (no failure for p = 29, 31, 37 up to 10⁸⁰; first failure at 41) only looked at L/X < p². It should be redone with this range included.

### p = 113, L = 10⁶⁰ (δ = 5·10⁻⁴)

* **The engine is checked at this scale.** `check_1e60.log`: deficiency shares of the size up-sets match referee 17's lattice and model values to within 10⁻⁴ at all ten values of τ from 4 to 30, and to 1.3·10⁻³ at τ = 2.
* **The second deficient range is present here too** (`sizecurve.py 113 1e60`):
  * first range: share up to 15.5%, shortfall about 9·10¹⁹;
  * second range (L/X ≈ 3,000p to 87,000p): share up to 0.47%, shortfall up to 1.7·10²¹.
* **The weight-direction scan at this scale is INVALID** (`fixed_113_1e60_INVALID.log`). It reported loss/n ≈ 10⁻¹⁵ even for the log direction, where referee 17 found about 6.6·10⁻⁴. The cause: the first `worst_loss` summed the integrand as a running total. Near t = 0 the terms are of size 10⁶⁰, and they swamp the deficient range.
* **The fix is written and tested but has not been run on the scan.** `worst_loss` now uses a maximum-subarray (Kadane) pass with no running total. `test_worst.py` checks it against a direct O(G²) search, including a case with terms 10⁴⁰ times larger at small t; both agree exactly.

## Status when stopped

* **Answered at L = 10¹⁹ only.** No weight direction tested beats the log direction for the per-group weighted loss. The worst is loss/n ≈ 5·10⁻⁵, and every tilt away from log lowers it.
* **The decisive scale is not done.** L = 10⁶⁰, where the deficiency share is 15%, is where a different direction could matter. To finish:
  * `python search.py 113 1e60 5e-4 fixed` (about 10 minutes; the Φ table is cached in `cache/`);
  * then `python summarize.py fixed_113_1e60.log`.
  * Possibly make one chunk of all n values in `worst_loss`, for speed.
* **Not covered at all:**
  * windows not centred on a highly divisible N;
  * primes other than 113 for the direction search;
  * an exact certificate of the second-range failures at p = 61 and 83;
  * a proof of the one-group-per-element accounting.
* **Nothing here is refereed or in the note or HANDOFF.md.** If kept, the coordinating session should add a pointer to this folder.
