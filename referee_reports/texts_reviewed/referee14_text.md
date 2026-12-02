# Text under review: an approximate form of the reduction, and which primes and lengths it leaves

*Draft of 12 November 2026. Notation and the results cited (Theorem R, Theorem D, Lemmas 9.8, 9.12, 9.13, Theorem G, Statement (M)) are those of `erdos708_note.md`, Sections 1 to 3, 9.6, 9.7 and 9.9, in the folder above this one. Two outside facts are used and marked [cited].*

Throughout, A is a set of n integers ≥ 2 with largest element M, x ≥ 0, I = {x+1, …, x+M}. For a prime p: Φ_p(y) is the number of p-rough integers in [1, y] (1 counted), Ψ_p(y) the number of p-smooth integers in [1, y] (1 counted), Z_p(K) the number of p-rough elements of a set K, m_p(u) the p-smooth part of u, S_p(L) = {u ≤ L : u is not p-smooth}. Weights are w = Σ_q z_q v_q with 0 ≤ z_q ≤ 1.

## Proposition A (Theorem R with an error term)

Let Y ≥ 3 be an integer and E ≥ 0 a real number. Suppose that for every weight w with z_q = 0 for all primes q ≥ Y,

  Σ_{k ≤ M} (w(k) − 2)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺ + E,    (1)

and that Y − π(Y − 1) ≥ 2n + E. Then g(A, x) < 2n + E + π(Y − 1).

*Proof.* Follow the proof of Theorem R (Section 3) with c = 2. Step 1: the optimal dual weight z is supported on primes dividing ∏S, all below Y, and has z ≤ 1; for it, Σ_{a ∈ S} w(a) ≤ 2s + Σ_{k ≤ M} (w(k) − 2)⁺ ≤ 2s + Σ_{b ∈ I} (w(b) − 1)⁺ + E by (1), so τ* ≤ 2s + E, and rounding gives |B_S| < 2s + E + π(Y − 1) when S ≠ ∅. Step 2 needs |B_S| + 2t − 1 < Y: if S ≠ ∅, |B_S| + 2t < 2n + E + π(Y − 1) ≤ Y; if S = ∅, 2t = 2n ≤ Y. Step 3 is unchanged and gives |B| ≤ |B_S| + 2t < 2n + E + π(Y − 1). ∎

## Proposition B (Theorem G with a defect)

Let w be a weight and M ≥ 1. For every prime p with z_p > 0 and every j ≥ 1 with L = ⌊M/p^j⌋ ≥ 1, let J_{p,j} be L consecutive elements of I/p^j, and suppose there is a set S′ ⊆ S_p(L) with |S_p(L) ∖ S′| ≤ δ_{p,j} and an injection φ : S′ → J_{p,j} with m_p(u) | φ(u). Then

  Σ_{b ∈ I} (w(b) − 1)⁺ ≥ Σ_{k ≤ M} (w(k) − 2)⁺ − Σ_{p, j} z_p δ_{p,j}.

*Proof.* The proof of Theorem G (Section 9.9), with one change in Step 3. There, for fixed (p, j), the function f(s) = ℓ(s + (j − 1) z_p, z_p) satisfies 0 ≤ f ≤ z_p and is non-decreasing, and w_{<p}(φ(u)) ≥ w_{<p}(u). So Σ_{c ∈ I/p^j} f(w_{<p}(c)) ≥ Σ_{u ∈ S′} f(w_{<p}(φ(u))) ≥ Σ_{u ∈ S′} f(w_{<p}(u)) ≥ Σ_{u ∈ S_p(L)} f(w_{<p}(u)) − z_p δ_{p,j}. Steps 1, 2 and 4 are unchanged. ∎

## Proposition C (hosts with exactly the right smooth part)

Let p be a prime, L ≥ 1 and J a set of L consecutive positive integers. There are S′ ⊆ S_p(L) and an injection φ : S′ → J with m_p(φ(u)) = m_p(u) for all u ∈ S′, such that

  |S_p(L) ∖ S′| ≤ Σ_{m p-smooth, m ≤ L/p} (Ψ_p(⌊L/m⌋) − 1) ≤ Σ_{N ≤ L, N p-smooth} d(N) ≤ Ψ_p(L) · max_{N ≤ L} d(N),

where d is the number of divisors.

*Proof.* For a p-smooth m let C_m = {u ∈ S_p(L) : m_p(u) = m}; these are the m·t with t ≤ ⌊L/m⌋ p-rough and t > 1, so |C_m| = Φ_p(⌊L/m⌋) − 1, and C_m = ∅ unless ⌊L/m⌋ ≥ p. The elements of J with p-smooth part exactly m are the m·i with i a p-rough element of J/m; there are Z_p(J/m) of them, and for different m these sets are disjoint. Send min(|C_m|, Z_p(J/m)) elements of C_m injectively to them. The number of elements of C_m left out is (Φ_p(ℓ) − 1 − Z_p(J/m))⁺ with ℓ = ⌊L/m⌋ ≥ p.

J/m contains ℓ consecutive integers; call them K. Let Q be the set of primes below p. By Lemma 9.8 and Theorem D (applied to the window K and the set Q), Z_p(K) = z₀(ℓ; Q) − z₂(ℓ; Q) − E₁(K; Q) + Δ(K; Q) ≥ z₀(ℓ; Q) − |Q| − Λ(ℓ; Q), and z₀(ℓ; Q) = Φ_p(ℓ). By Lemma 9.12, Λ ≤ U, and the injection in the proof of Lemma 9.13 sends the U units to distinct integers k ≤ ℓ of the form ∏D · v with D ⊆ Q, |D| ≥ 2, and all prime factors of v smaller than min D; these k are p-smooth and have at least two distinct prime factors. Since ℓ ≥ p, the |Q| primes below p are also p-smooth integers ≤ ℓ, with one prime factor. So |Q| + Λ(ℓ; Q) ≤ Ψ_p(ℓ) − 1 (the integer 1 is not used). Hence the number left out of C_m is at most Ψ_p(ℓ) − 1.

Summing over m: Σ_m (Ψ_p(⌊L/m⌋) − 1) ≤ #{(m, m′) : m, m′ p-smooth, m′ ≥ 2, m m′ ≤ L} ≤ Σ_{N ≤ L p-smooth} d(N). ∎

## Corollary D (small primes cost little)

Let P₀ ≥ 2 and let w be a weight, M ≥ 1. In Proposition B one may take, for every prime p ≤ P₀, δ_{p,j} ≤ Ψ_p(M) · d_max(M), with d_max(M) = max_{N ≤ M} d(N). The total contribution of the primes p ≤ P₀ to the error term of Proposition B is therefore at most

  E_small(M, P₀) = π(P₀) · log₂ M · Ψ_{P₀⁺}(M) · d_max(M),

where Ψ_{P₀⁺}(M) is the number of integers up to M with all prime factors ≤ P₀.

## Theorem (what remains)

Fix a real A₀ with 1 < A₀ < 3/2. Suppose that for all sufficiently large n the following holds, with P₀ = (log n)^{A₀}:

  (M*) for every prime p with P₀ < p < 3n, every L with 1 ≤ L < 8n³/p, and every set J of L consecutive positive integers, there is an injection φ : S_p(L) → J with m_p(u) | φ(u).

Then g(n) ≤ (2 + o(1)) n.

*Proof.* Let A, M, x be as above with n large. If M ≤ 2n, B = I works. If M ≥ 8n³, then g(A, x) ≤ 2n [cited: H. Chen's repository states "if a_n ≥ 8n³ then 2n integers always suffice", as proved; not verified here]. Let 2n < M < 8n³. Put E = E_small(M, P₀) and let Y be the least integer with Y − π(Y − 1) ≥ 2n + E.

*E = o(n).* π(P₀) log₂ M ≤ (log n)^{O(1)}. d_max(M) ≤ M^{O(1/log log M)} = n^{o(1)} [standard]. Ψ(x, (log x)^a) = x^{1 − 1/a + o(1)} for fixed a > 1 [cited: de Bruijn; not verified here]; with x = M < 8n³ and (log n)^{A₀} ≤ (log x)^{A₀} this gives Ψ_{P₀⁺}(M) ≤ n^{3(1 − 1/A₀) + o(1)}, and 3(1 − 1/A₀) < 1. So E ≤ n^{1 − η} for some η > 0 and large n, Y = (2 + o(1)) n, and in particular Y < 3n.

*Inequality (1) holds with this E.* Let w be supported on the primes below Y. Apply Proposition B. For p ≤ P₀ use Corollary D. For P₀ < p < Y and L = ⌊M/p^j⌋ < 8n³/p use (M*), so δ_{p,j} = 0. Hence the error term is at most E.

Proposition A now gives g(A, x) < 2n + E + π(Y − 1) = (2 + o(1)) n. ∎

**Remark.** For P₀ < p the lengths in (M*) satisfy log L < 3 log n + 3 ≤ 3 p^{1/A₀} + 3. So (M) is needed, for each prime p, only for window lengths L < exp(3 p^{1/A₀} + 3), and not for p ≤ (log n)^{A₀}.
