# Jacobsthal's function from Theorem D: what is proved and what is not

*11 November 2026. Working note by the session that wrote `check_M/`. Nothing here is refereed.*

## What is proved (given Theorem D)

Let Q be the first k primes, x = p_k, and j(p_k#) Jacobsthal's function (the least m such that every
m consecutive integers contain one coprime to p_k#). Theorem D with Lemma 9.8 gives, for every window J
of L consecutive positive integers,

  #{b ∈ J : no prime factor in Q} ≥ z0(L; Q) − k − Λ(L; Q).

So **j(p_k#) ≤ L_D(k) := the least L with z0(L; Q) − k − Λ(L; Q) ≥ 1.** That is all that is proved.

## What was computed

| k | true j (A048670) | L_D(k) | L_D / (k² log k) | log L_D / log x |
|---|---|---|---|---|
| 20 | 174 | 827 | 0.69 | |
| 40 | 538 | 3,733 | 0.63 | 1.596 |
| 58 | 954 | 8,713 | 0.64 | |
| 160 | — | 81,178 (bisection) | 0.63 | 1.651 |
| 320 | — | 380,401 (bisection) | 0.64 | 1.677 |
| 640 | — | 1,753,727 (bisection) | 0.66 | 1.698 |
| 1280 | — | 8,069,231 (bisection) | 0.69 | 1.718 |

L_D(k) ≥ true j for all k ≤ 58 (an independent check of Theorem D).

**The constant is drifting upward** (0.63, 0.64, 0.66, 0.69 for k = 160 to 1280, about +0.02 per doubling of k),
and the exponent runs slightly ahead of the k² log k prediction (1.698 and 1.718 against 1.695 and 1.711). So the
evidence now points against L_D = O(k² log k): the bound seems to grow somewhat faster, possibly towards
Iwaniec's k² log² k. Log: `jacobsthal_big_640_1280.log`. Scripts: `jacobsthal_D.py`
(exact least L, k ≤ 58), `jacobsthal_scale.py` (1.02 grid), `jacobsthal_big.py` (bisection, larger k).

## The claim that is NOT proved

"L_D(k) = O(k² log k) for all k." **Most likely false** (see "Second push" below). If true it would improve Iwaniec's 1978 bound j(p_k#) ≪ (k log k)²
by a factor log k. The best known results are Iwaniec's (asymptotic, unknown constant) and
Costello–Watts' computation h(k) ≤ 0.2775 k² log k for 50 ≤ k ≤ 10⁴ (a finite range, better constant).

## Why the data cannot settle it

Write L = x^u. For 1 < u < 2, z0(L; Q) = 1 + π(L) − π(x), so the bound holds at L iff Λ(L; Q) ≤ π(L) − 2k,
roughly Λ/π(L) < 1.

* **k² log k growth** means the crossing exponent is u(x) = 2 − (log log x + c)/log x, creeping up to 2.
  The data fit this up to k = 320 (predicted 1.595 / 1.676 at x = 173 / 2129; measured 1.596 / 1.677) but
  then run ahead of it (k = 640, 1280: predicted 1.695, 1.711; measured 1.698, 1.718).
* **A scale-invariant model** of the recursion (q = x^α, p = x^β, Φ(y, q) ≈ (y/log q) ω(log y/log q),
  Λ(y; primes < q) ≈ (y/log y) G(log y/log q)) predicts instead that u(x) tends to a constant u*
  solving G(u*) = 1. In that model the pairs q < p with y = L/(qp) < q (each contributes exactly 1)
  give G ⊇ ln(1/(u − 1)), and the pairs with y ≥ q give an integral of min(vω(v), G(v)) with
  v = (u − α − β)/α. If u* < 2 the bound would even give a power saving x^{u*}, which would be a much
  larger claim; if the model's corrections (small primes q, where the caps n_q are tiny, and log log
  factors in the count of products of two primes) push G above 1 near u = 2, the bound is worse than
  k² log k.
* The two pictures differ by terms of relative size (log log x)/log x. At x = 2129 that is 0.27; at
  k = 10⁶ it is still about 0.18. No feasible computation separates them.

## Second push (same day): the large-scale limit of the recursion

**Direct measurement at fixed scale** (`lambda_scale.py A`): Λ(x^u; first k primes)/π(x^u).

| k | u = 1.5 | u = 1.6 | u = 1.7 | u = 1.8 |
|---|---|---|---|---|
| 40 | 0.94 | 0.85 | 0.74 | 0.64 |
| 160 | 1.18 | 1.03 | 0.89 | 0.76 |
| 640 | 1.33 | 1.16 | 0.99 | 0.83 |
| 1280 | 1.39 | 1.20 | 1.03 | 0.87 |

The bound holds at x^u when this is below about 1. At every fixed u the ratio keeps rising with k, so the
crossing exponent keeps moving up.

**Inner levels** (`lambda_scale.py B`): (n_q + Λ(q^v; primes < q)) / Φ(q^v, q) for q = 53 … 809 rises with q
at every v (v = 2: 0.38, 0.41, 0.45, 0.47, 0.49). For v ≥ 2 the cap n_q + Λ is the smaller term, for v = 1.5
the count Φ is.

**Continuum limit** (`lambda_limit.py`, heuristic). Writing Λ(Q^u; primes < Q) ~ (y/log y) G(u) and
Φ(y, q) ~ (y/log y) F(log y/log q) with F(v) = vω(v) (Buchstab), the recursion becomes
G(u) = B(u) + u ∫₀¹ dβ/(β(u − β)) ∫_{v ≥ max(1, u/β − 2)} min(F(v), G(v)) dv/v, B(u) = ln(1/(u − 1)) on (1, 2].
Solved by monotone iteration (grid 0.01 and 0.004 agree to 1e-4):

| u | 1.5 | 1.7 | 1.8 | 1.9 | 2.0 | 2.5 | 3.0 |
|---|---|---|---|---|---|---|---|
| G(u) | 2.39 | 1.72 | 1.45 | 1.22 | **1.0055** | 0.60 | 0.31 |
| F(u) | 1 | 1 | 1 | 1 | 1 | 1.41 | 1.69 |

The bound holds at x^u iff G(u) < F(u): the crossing is at **u* ≈ 2.004**. So, if the model is the true limit,
L_D(k) = x^{2.004 + o(1)} with x = p_k: the bound is not O(k² log k), gives no power saving, and is (very
slightly) worse than Iwaniec's x² asymptotically. The finite data are far below the limit values and
converge slowly, but move toward them at every u. The margin G(2) − 1 ≈ 0.005 is small, so this is a
strong indication, not a proof; a 1/log q extrapolation of the inner data (which gave ≈ 0.65 at v = 2)
underestimates the limit badly and should not be used.

## What a proof would need

An asymptotic (or a rigorous upper bound) for the recursion
Λ(y; primes < Q) = Σ_{q<p<Q, qp ≤ y} min( Φ(y/(qp), q), π(q) − 1 + Λ(y/(qp); primes < q) )
at y ≈ C Q²/log Q, strong enough to show Λ ≤ (1 − ε) π(y). The crude bounds available in the note
(Λ ≤ U ≤ z2, Lemmas 9.12–9.13) are far too weak here (U counts every product of four primes with smallest
prime 3, which already exceeds π(y) once log log y > 3). The split of Λ at the crossing is spread over
q from x^0.2 to x^0.8 (see `jacobsthal_big.py` output), so no single range of q can be dropped.
