# Referee 17 report: restricted (M), Claims 1 and 2

*Saved by the coordinating session from the text the referee returned; the harness did not let the referee write files outside its scripts. The referee wrote its own code, which is in this folder. It did not reuse `settle_M/centred_psi.py` or anything else in `restricted_M/`. Nothing was posted or sent.*

## Verdicts

| Claim | Grade | Reason |
|---|---|---|
| 1. Restricted (M) fails at n ≈ 2.1·10¹¹ | **CONFIRMED** | Every step checks. The referee's own counter reproduces S, H and A exactly. In the hinge accounting this instance costs 1, or 0.09% of n if all violating sources are used. |
| 2a. The saddle-point model is accurate | **CONFIRMED** | E/A is within 8.4·10⁻⁵ of the exact value over 160 comparisons. Beyond 64-bit range the model agrees with an almost exact lattice-point count to about 10⁻⁷ in frac. |
| 2b. frac and log₁₀ S at the four large cases | **CONFIRMED** | Rigorous lower bounds: frac ≥ 0.1554, 0.2993, 0.5405 and 0.8226. The instance condition holds in all four. |
| 2c. frac → 1, and "per-group injections (Theorem G route) cannot give (2+o(1))n" | **CONFIRMED WITH REPAIRS** | The heuristic is sound but has not been written as a proof. The four computed cases are not in the stated α ≥ 1/3 regime. "The Theorem G route" overstates: the per-group *weighted* inequality loses at most about 0.1% of n on this family. |

Nothing here bears on (H_2).

## Claim 1

* **The formulas.** Checked against brute force on actual integers: a real N = ∏q^(⌈log_q L⌉+1), and m_p by trial division.
  * Cases: p from 5 to 29, L up to 12,000. Every case with t < p² agrees exactly.
  * Negative control: for t > p² the formula for S is wrong, as it should be (`brute_formula.log`).
  * There is no factor-2 or off-by-one error in H = G(a) + G(a′) + 1.
* **The counts.** The referee's own meet-in-the-middle counter gives, for p = 113, L = 3·10¹⁸, t = 1356: S = 214,941,171,975, H = 214,744,268,486, A = 36,072,060,471. These are identical to the certificate (`reproduce_cert.log`).
* **The set A.**
  * **Hall.** Any H + 1 sources have all their neighbours among the H hosts, so the violating family has size exactly H + 1, with deficiency 1.
  * **Group.** Each source is u = m·r with r a prime in [113, 1356], so 113u lies in T_{113,1}. This includes r = 113.
  * **L is not a source.** L = 2¹⁸·3·5¹⁸ is smooth.
  * **Window.** With M = 113L, I/113 has exactly L elements, so the weaker form "inject into all of I/p^j" is defeated too.
  * **Constraints.** P⁺(a) ≤ 1327 < Y, and 2n ≈ 4.3·10¹¹ < M ≈ 3.4·10²⁰ < 8n³ ≈ 7.9·10³⁴.
* **What Theorem R needs.** It needs only Σ_{a∈S} w(a) ≤ 2s + Σ_b (w(b) − 1)⁺ at the LP-optimal z. Restricted (M) implies the A-restricted Theorem G, which implies this. So restricted (M) is sufficient, not necessary.
* **Cost of a shortfall.** D unplaced sources cost at most z_p·D ≤ D, since each unmatched term ℓ ≤ z_p ≤ 1. That gives g < 2n + D_total + π(Y − 1), so only D_total = o(n) is harmless.

## Claim 2

### The model is accurate

* There were 160 comparisons: p ∈ {61, 83, 113, 151}, L from 10¹⁴ to 10¹⁷, τ from 2 to 20.
  * Largest error in E/A: 1.6·10⁻⁵ (p = 61), 2.4·10⁻⁵ (83), 6.8·10⁻⁵ (113), 8.4·10⁻⁵ (151).
  * Error in frac at most 1.4·10⁻⁴ where |frac| < 1.
* At the certified cases:
  * (113, 3·10¹⁸): frac 0.000918 (model) against 0.000916 (exact);
  * (151, 10¹⁹): 0.009000 against 0.008996.
* frac and E/A are scale-free, so Ψ_HT's nearly constant +0.3% overestimate cancels out.

### Independent check beyond 64 bits

* `lattice_dp.py` counts Ψ as lattice points in a simplex, with log q rounded to a grid of step δ. Rounding down gives an upper bound and rounding up a lower bound.
* It reproduces the exact frac and E/A at 3·10¹⁸.
* At the four large cases the floor, round and ceiling versions agree with the model to about 10⁻⁷ in frac (8·10⁻⁶ at p = 10007, τ = 2).

### The four cases

τ ∈ [2, 30], on a fine grid and then refined by golden-section search.

| p, L | α(L,p) | τ* | frac | log₁₀ S | instance margin (dex) | target frac / log₁₀ S |
|---|---|---|---|---|---|---|
| 113, 10⁶⁰ | 0.157 | 4.903 | 0.1556 | 20.473 | +0.09 | 0.155 / 20.5 |
| 307, 10⁸⁰ | 0.206 | 3.863 | 0.2994 | 30.934 | +3.74 | 0.298 / 31.0 |
| 1009, 10²⁰⁰ | 0.198 | 2.793 | 0.5413 | 69.842 | +2.48 | 0.540 / 69.8 |
| 10007, 10⁸⁰⁰ | 0.231 | 2.190 | 0.8328 | 281.098 | +13.4 | 0.828 / 281.2 |

* The small differences from the targets come from the τ resolution. The targets correspond to τ ≈ 4.0 for p = 307 and τ ≈ 2.3–2.4 for p = 10007.
* S ≥ (pL/8)^{1/3} holds in all four. For p = 113 the margin is thin: a factor of 1.23.

### Rigorous lower bounds (`lattice_cert.log`)

These use no saddle-point model. They come from the floor and ceiling lattice counts, padded by a factor 1 ± 10⁻⁹, with S_lo and H_up computed separately.

| p | t | frac at least |
|---|---|---|
| 113 | 554 | 0.15545 |
| 307 | 1186 | 0.29929 |
| 1009 | 2818 | 0.54052 |
| 10007 | 21915 | 0.82263 |

In all four, S_lo > H_up and the instance condition holds with S_lo. The bounds depend on the referee's dynamic programme being correct; it reproduced the exact values at 3·10¹⁸.

### The heuristic is right, and cleaner than stated

* At t = 2p every prime term of H vanishes, since ⌊a/r⌋ ≤ X for every r ≥ p. So H = Ψ(a) + Ψ(a′) − 2Ψ(X) + 1 ≤ 2Ψ(L) + 1, with no estimate needed.
* Meanwhile S ≥ Σ_{p≤r≤3p/2} (Ψ(L/r) − Ψ(L/2p)) ≫ Ψ(L) p^{1−α}/log p.
* For fixed τ > 2, frac tends to a constant below 1, so τ → 2 is essential. Numerically the best τ does tend to 2.

### The four computed cases are outside the heuristic's regime

* They have α ≈ 0.16–0.23. They meet the instance condition only because log Ψ(L) ≈ (α + 1/log p) log L.
* At a fixed α < 1/3 that condition eventually fails as p → ∞, so an infinite family needs α ≥ 1/3.
* At α = 1/3 (`heuristic_alpha.log`):

| p | best frac | at τ | instance margin (dex) |
|---|---|---|---|
| 113 | 0.016 | 10.95 | 4.8 |
| 307 | 0.149 | 5.6 | 7.1 |
| 1009 | 0.349 | 3.45 | 12.6 |
| 10007 | 0.717 | 2.39 | 41 |
| 100003 | 0.909 | 2.10 | 146 |

* At τ = 2 exactly, frac is still negative for p ≤ 1009.

### The local estimate d^{−α}

For d ≤ 4p at α = 1/3, its deviation from the HT ratio is:

| p | deviation |
|---|---|
| 113 | 7.3% |
| about 300 | 4.7% |
| about 1000 | 2.5% |
| about 10⁴ | 0.63% |
| 10⁵ | 0.15% |

That is adequate asymptotically, and quantitatively from about p ≥ 10³. At p ≈ 100 it is crude.

### What a proof needs

1. The exact formulas for S and H, which are elementary.
2. A uniform local estimate Ψ(x/d) = d^{−α}Ψ(x)(1 + O(1/u + log p/p)) for d ≤ 2p. This would follow from Hildebrand–Tenenbaum (1986), Theorem 1, applied at x and at x/d: the shift α(x/d) − α(x) = O(log d/φ₂), with φ₂ ≍ log x·log p, so the correction is O(1/u). Their local theorem for Ψ(cx, y) would also do. These citations are from memory and should be checked against the source.
3. Chebyshev's bound for π(3p/2) − π(p).
4. A lower bound for log Ψ(L) giving S ≥ (pL/8)^{1/3} when α ≥ 1/3.
5. L = 10^k or 2^k, so that L is smooth and not a source.

This is short and standard, but it has not been written. So far only the specific (p, L) above are certified.

## The conclusion is too strong as phrased

Theorem G's proof uses each group's injection only to get, for the single weight z at hand,

  ∫₀^{z_p} [host(U_θ) − src(U_θ)] dθ ≥ 0,

over half-space up-sets in the direction of z.

Take the weights z_q = κ log q, the direction of the counterexample's up-set. Then the loss for **any** set A in this group is at most n·log(T_hi/T_lo)/log(L/T_lo), where [T_lo, T_hi] is the deficient interval (checked to be a single interval). The computed loss as a fraction of n (`weighted_loss.log`):

| Case | Loss / n |
|---|---|
| the four large cases | 6.6·10⁻⁴, 9.3·10⁻⁴, 6.2·10⁻⁴, 2.4·10⁻⁴ |
| α = 1/3, p = 10⁵ | 1.5·10⁻⁴ |
| the certified case at 3·10¹⁸ | 3·10⁻⁶ |

Meanwhile the Hall deficiency D is as large as 0.83n.

The correct statement is: **per-group injections (restricted (M), or any per-group Hall condition with o(n) total deficiency) cannot give (2+o(1))n.** It should not say that "Theorem G-type per-group arguments" cannot. Other weight directions were not ruled out.

The exact, zero-loss per-group weighted inequality does fail in sign for the threshold weight with small z_p. So a proof of (H_2) through Theorem G's decomposition must either move slack between groups or tolerate a loss of o(n). (H_2) itself, and its A-restricted form, are untouched.

## Other checks

* E/A and frac were each tested directly; there is no regime where one is right and the other wrong.
* The large instances are legitimate: L = 10^k is not a source, I/p has exactly L elements, n = S + 1, and P⁺(a) ≤ τ*·p ≪ Y.
* frac has an interior maximum in τ ∈ [2, 30] in every case. The τ that maximises E/A is a different, larger value with a smaller frac.
* For fixed p and L → ∞, frac tends to a positive constant, but the instance condition then fails, so an infinite family needs p → ∞.
