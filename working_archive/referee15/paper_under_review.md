# Text under review: sets of numbers with at most three prime factors, and a reduction for four

*Draft of 11 November 2026. Produced by an AI system; not checked by a human. The results cited from `erdos708_note.md` (in the folder above this one) are listed in Section 0 and are to be taken as given; what is under review is Sections 1 to 4.*

## 0. Setting and cited results

A is a set of n integers ≥ 2 with largest element M; x ≥ 0 is an integer; I = {x+1, …, x+M}; g(A, x) is the least size of a set B ⊆ I with ∏A | ∏B. Ω(a) is the number of prime factors of a with multiplicity, P⁺(a) the largest prime factor.

A *weight* is w = Σ_q z_q v_q with 0 ≤ z_q ≤ 1 for every prime q (v_q the q-adic valuation). For a prime p, w_{<p} = Σ_{q<p} z_q v_q and Ω_{<p}(k) = Σ_{q<p} v_q(k). For s ≥ 0, 0 ≤ z ≤ 1: ℓ(s, z) = (s + z − 1)⁺ − (s − 1)⁺.

For a finite set K of integers and d ≥ 1: K/d = {b/d : b ∈ K, d | b}. If K consists of L consecutive positive integers, K/d consists of at least ⌊L/d⌋ consecutive positive integers.

For a set Q of primes: z₀(ℓ; Q) is the number of u ≤ ℓ divisible by no prime of Q (z₀(0; Q) = 0), and Z(K; Q) the number of elements of K divisible by no prime of Q. Q_{<a} = {r ∈ Q : r < a}.

**[C1] (proof of Theorem R, Section 3 of the note, with c = 2).** Let Y ≥ 3 be an integer with Y − π(Y − 1) ≥ 2n and S = {a ∈ A : P⁺(a) < Y}. The proof of Theorem R uses the hinge inequality only once, in the step "Value", for one weight w supported on the primes dividing ∏S, in the form Σ_{a ∈ S} w(a) ≤ 2|S| + Σ_{b ∈ I} (w(b) − 1)⁺. Everything else in that proof is unconditional and gives g(A, x) < 2n + π(Y − 1).

**[C2] (Steps 1 and 2 of the proof of Theorem G, Section 9.9).** For every weight w and every finite set X of positive integers,
 Σ_{n ∈ X} (w(n) − 1)⁺ = Σ_p Σ_{j ≥ 1} Σ_{c ∈ X/p^j} ℓ( w_{<p}(c) + (j − 1) z_p, z_p ).
In detail: if n has the prime factors r₁ ≤ … ≤ r_Ω (with multiplicity) and σ_i = z_{r₁} + … + z_{r_i}, then (w(n) − 1)⁺ = Σ_i ℓ(σ_{i−1}, z_{r_i}), and if r_i is the j-th copy of the prime p then σ_{i−1} = w_{<p}(n) + (j − 1) z_p = w_{<p}(n/p^j) + (j − 1) z_p. Also 0 ≤ ℓ(s, z) ≤ z and ℓ is non-decreasing in s.

**[C3] (Theorem D with Lemma 9.8, Section 9.7; the sentence "In words" after Theorem D).** For every finite set Q of primes, every ℓ ≥ 1 and every set K of ℓ consecutive positive integers, Z(K; Q) ≥ z₀(ℓ; Q) − |Q| − Λ(ℓ; Q), where Λ ≥ 0 is defined by the recursion in Section 9.7.

**[C4] (Lemma 9.12).** Λ(ℓ; Q) ≤ U(ℓ; Q) := Σ_D m_D, the sum over the sets D ⊆ Q with |D| even, |D| ≥ 2 and ∏D ≤ ℓ, where r_D = min D, L_D = ⌊ℓ/∏D⌋ and m_D = min( |Q_{<r_D}|, z₀(L_D; Q_{<r_D}) ).

**[C5] (proof of Lemma 9.13).** For D as in [C4] let V(D) = {u ≤ L_D : every prime factor of u is smaller than r_D, and at most one prime of Q divides u}, with elements v₁ < v₂ < …. Then |V(D)| ≥ m_D, and the map (D, i) ↦ ∏D · v_i (1 ≤ i ≤ m_D) is injective, with all values ≤ ℓ.

## 1. Lemma H

**Lemma H.** Let p be a prime, H a set of primes below p, L ≥ 1 and J a set of L consecutive positive integers. Then

 #{c ∈ J : some prime of H divides c} ≥ #{u ≤ L : some prime of H divides u, and u has a prime factor ≥ p}.

*Proof.* For a ∈ H put Q_a = H_{<a}, n_a = |Q_a|, ℓ_a = ⌊L/a⌋.

*Step 1.* Sort the elements of J that are divisible by a prime of H by the smallest such prime a: they are the numbers a·j with j ∈ J/a divisible by no prime of Q_a. So #{c ∈ J : some prime of H divides c} = Σ_{a ∈ H} Z(J/a; Q_a). In the same way #{u ≤ L : some prime of H divides u} = Σ_{a ∈ H} z₀(ℓ_a; Q_a).

*Step 2.* If ℓ_a ≥ 1, J/a contains a set K of ℓ_a consecutive positive integers, so by [C3] Z(J/a; Q_a) ≥ Z(K; Q_a) ≥ z₀(ℓ_a; Q_a) − n_a − Λ(ℓ_a; Q_a). Also Z ≥ 0. So, with m_a = min( z₀(ℓ_a; Q_a), n_a + Λ(ℓ_a; Q_a) ) (and m_a = 0 when ℓ_a = 0),
 Z(J/a; Q_a) ≥ z₀(ℓ_a; Q_a) − m_a.

*Step 3.* Claim: Σ_{a ∈ H} m_a ≤ #{k ≤ L : P⁺(k) ∈ H}.
Let a ∈ H with ℓ_a ≥ 1, and write Q = Q_a, ℓ = ℓ_a. Since min(α, β + γ) ≤ min(α, β) + γ for γ ≥ 0, and by [C4], m_a ≤ min(z₀(ℓ; Q), n_a) + U(ℓ; Q). We give min(z₀(ℓ; Q), n_a) + U(ℓ; Q) distinct integers k ≤ L with P⁺(k) = a.
 (i) Let V_a = {v ≤ ℓ : every prime factor of v is smaller than a, and at most one prime of H divides v}. It has at least min(z₀(ℓ; Q), n_a) elements: if ℓ < a, every v ≤ ℓ has all its prime factors below a, and those divisible by no prime of Q are divisible by no prime of H, so V_a contains all z₀(ℓ; Q) of them; if ℓ ≥ a, V_a contains 1 and the n_a primes of Q. Take the numbers a·v for the first min(z₀(ℓ; Q), n_a) elements v of V_a.
 (ii) For each D as in [C4] (for the pair (ℓ, Q)) and 1 ≤ i ≤ m_D take a·∏D·v_i with v_i as in [C5].
 All these numbers are ≤ a·ℓ ≤ L. Their prime factors other than the one factor a are smaller than a (the primes of D lie in Q = H_{<a}, and the prime factors of v are smaller than a, resp. than min D), so P⁺(k) = a and k/a determines the rest. In (i), at most one prime of H divides k/a; in (ii), the at least two primes of D ⊆ H divide k/a. So a number of kind (i) is never one of kind (ii); the numbers of kind (i) are distinct because the v are; those of kind (ii) are distinct by [C5]. Numbers belonging to different a have different largest prime factors. This proves the claim.

*Step 4.* By Steps 1 to 3,
 #{c ∈ J : some prime of H divides c} ≥ #{u ≤ L : some prime of H divides u} − #{k ≤ L : P⁺(k) ∈ H}.
Every k with P⁺(k) ∈ H is divisible by a prime of H and has no prime factor ≥ p. So the right side is at least the number of u ≤ L that are divisible by a prime of H and have a prime factor ≥ p. ∎

## 2. Proposition T (at most three prime factors)

**Proposition T.** Let Y ≥ 3 be an integer with Y − π(Y − 1) ≥ 2n. Suppose every a ∈ A with P⁺(a) < Y has Ω(a) ≤ 3. Then g(A, x) < 2n + π(Y − 1) for every x. In particular g(A, x) ≤ 2n + O(n / log n) for every set A of n integers ≥ 2 all of which have at most three prime factors.

*Proof.* Let S = {a ∈ A : P⁺(a) < Y}. Since w(a) ≤ 2 + (w(a) − 2)⁺, by [C1] it is enough to prove, for every weight w,

 (∗) Σ_{a ∈ S} (w(a) − 2)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺.

By [C2] with X = I the right side is Σ_p Σ_{j ≥ 1} Σ_{c ∈ I/p^j} ℓ(w_{<p}(c) + (j − 1) z_p, z_p), a sum of non-negative terms, one inner sum for each pair (p, j).

Let a ∈ S. If Ω(a) ≤ 2 then w(a) ≤ 2. Let a = r₁ r₂ r₃ with primes r₁ ≤ r₂ ≤ r₃. Since z_{r₃} ≤ 1, (w(a) − 2)⁺ ≤ (z_{r₁} + z_{r₂} − 1)⁺ = ℓ(z_{r₁}, z_{r₂}). Put p = r₂.

*Case A: r₁ = r₂ = p.* The term is ℓ(z_p, z_p), and u = a/p² = r₃ ≤ ⌊M/p²⌋; different a of this case (with the same p) give different u, so there are at most ⌊M/p²⌋ of them. Every c ∈ I/p² has ℓ(w_{<p}(c) + z_p, z_p) ≥ ℓ(z_p, z_p), and I/p² has at least ⌊M/p²⌋ elements. So the inner sum of the pair (p, 2) is at least the sum of the terms of the elements of Case A with this p.

*Case B: r₁ < r₂ = p.* The term is ℓ(z_{r₁}, z_p). Put u = a/p = r₁ r₃ ≤ L := ⌊M/p⌋. Then r₃ ≥ p, w_{<p}(u) = z_{r₁}, and different a of this case (with the same p) give different u. For 0 ≤ z ≤ 1 and s ≥ 0, ℓ(s, z) is the measure of the set of θ ∈ [1 − z, 1) with θ < s. Fix θ ∈ [1 − z_p, 1) and let H = {r < p : z_r > θ}. If u counts at θ (that is, z_{r₁} > θ) then r₁ ∈ H divides u and u has the prime factor r₃ ≥ p. If c is divisible by a prime of H then w_{<p}(c) > θ. Let J be L consecutive elements of I/p (if L = 0 there is nothing to prove). By Lemma H,
 #{c ∈ J : w_{<p}(c) > θ} ≥ #{c ∈ J : some prime of H divides c} ≥ #{u ≤ L : some prime of H divides u, u has a prime factor ≥ p} ≥ #{sources u of this case with z_{r₁} > θ}.
Integrating over θ ∈ [1 − z_p, 1): Σ_{c ∈ I/p} ℓ(w_{<p}(c), z_p) ≥ Σ_u ℓ(w_{<p}(u), z_p), the sum over the sources of Case B with this p. So the inner sum of the pair (p, 1) is at least the sum of the terms of the elements of Case B with this p.

Each a ∈ S with Ω(a) = 3 belongs to exactly one case and one prime p, and the pairs (p, 1), (p, 2) for different p are different. Summing gives (∗). The last sentence of the proposition follows with the least admissible Y, for which Y = (2 + o(1)) n and π(Y − 1) = O(n / log n). ∎

## 3. Proposition F (reduction of the four-factor case)

**Statement (H4).** For every prime p, all z_r ∈ [0, 1] (r < p prime), every θ with 0 ≤ θ < 1, every L ≥ 1 and every set J of L consecutive positive integers,

 #{c ∈ J : w_{<p}(c) > θ} ≥ #{u ≤ L : u has a prime factor ≥ p, Ω_{<p}(u) ≤ 2, w_{<p}(u) > θ}.

**Proposition F.** Assume (H4). Let Y ≥ 3 be an integer with Y − π(Y − 1) ≥ 2n, and suppose every a ∈ A with P⁺(a) < Y has Ω(a) ≤ 4. Then g(A, x) < 2n + π(Y − 1) for every x.

*Proof.* As in the proof of Proposition T it is enough to prove (∗). Let a ∈ S with Ω = Ω(a) ∈ {3, 4}, prime factors r₁ ≤ … ≤ r_Ω, x_i = z_{r_i}, σ_i = x₁ + … + x_i. Since x_Ω ≤ 1 and (σ₁ − 1)⁺ = 0,

 (w(a) − 2)⁺ ≤ (σ_{Ω−1} − 1)⁺ = Σ_{i=2}^{Ω−1} ℓ(σ_{i−1}, x_i).

For 2 ≤ i ≤ Ω − 1 let p = r_i and let j be such that r_i is the j-th copy of p among r₁, …, r_Ω. By [C2] the i-th term is ℓ(w_{<p}(u) + (j − 1) z_p, z_p) with u = a/p^j ≤ ⌊M/p^j⌋. Call u a *source at (p, j)*. For a fixed pair (p, j) different a give different u, and one a uses a pair (p, j) for at most one i. The number of prime factors of u below p is Ω_{<p}(u) = i − j ≤ 2, and u has Ω − i ≥ 1 prime factors ≥ p. Since i ≤ 3, j ≤ 3. It is enough to show for each pair (p, j) that the inner sum Σ_{c ∈ I/p^j} ℓ(w_{<p}(c) + (j − 1) z_p, z_p) is at least the sum of the terms of the sources at (p, j). Let L = ⌊M/p^j⌋ ≥ 1 and J a set of L consecutive elements of I/p^j. Both sides are integrals over θ ∈ [1 − z_p, 1) of the number of c ∈ J, resp. of sources u, with w_{<p}(·) + (j − 1) z_p > θ; we compare these numbers for each θ.

* j = 3. Then i = 3 and Ω_{<p}(u) = 0, so a source counts at θ iff 2z_p > θ, and then every c ∈ J counts. There are at most L sources and J has L elements.
* j = 2. Then Ω_{<p}(u) ≤ 1. If θ < z_p every c ∈ J counts, and there are at most L sources. If θ ≥ z_p, put θ′ = θ − z_p ∈ [0, 1) and H = {r < p : z_r > θ′}. A source counts only if w_{<p}(u) > θ′ ≥ 0; then u has exactly one prime factor r below p, r ∈ H, and u has a prime factor ≥ p. Every c divisible by a prime of H counts. Lemma H gives the inequality.
* j = 1. Then Ω_{<p}(u) ∈ {1, 2}, u has a prime factor ≥ p, and a source counts at θ iff w_{<p}(u) > θ; c counts iff w_{<p}(c) > θ. This is (H4) for (p, z, θ, L, J). ∎

## 4. A sufficient condition for (H4) without windows

Fix p, the weights z_r (r < p), θ ∈ [0, 1), L and J as in (H4). Let W be the set of primes r < p with z_r > 0, with a total order ≺ in which r ≺ r′ implies z_r ≥ z_{r′}; write r ⪯ r′ for "r ≺ r′ or r = r′". Call r ∈ W *heavy* if z_r > θ and *light* otherwise. For r ∈ W let Q_r = {s ∈ W : s ≺ r}. The *cores* are: n = h for h heavy, with Q_n = Q_h; and n = r r′ for light r ⪯ r′ with z_r + z_{r′} > θ, with Q_n = Q_{r′}. For a core n let 𝒞_n = {n·j : j ≥ 1 divisible by no prime of Q_n} and ℓ_n = ⌊L/n⌋.

**Proposition F2.** (a) The sets 𝒞_n are pairwise disjoint and every c ∈ 𝒞_n has w_{<p}(c) > θ. (b) Every u ≤ L counted on the right side of (H4) lies in some 𝒞_n. (c) #(𝒞_n ∩ [1, L]) = z₀(ℓ_n; Q_n) and #(𝒞_n ∩ J) ≥ max(0, z₀(ℓ_n; Q_n) − |Q_n| − Λ(ℓ_n; Q_n)). (d) Consequently (H4) holds for (p, z, θ, L, J) whenever

 (★) Σ_n min( z₀(ℓ_n; Q_n), |Q_n| + Λ(ℓ_n; Q_n) ) ≤ #{k ≤ L : k ∈ ∪_n 𝒞_n, and k has no prime factor ≥ p or Ω_{<p}(k) ≥ 3}.

*Proof.* (a) For c divisible by a prime of W let y₁(c) be the ≺-first prime of W dividing c and, if c/y₁(c) is divisible by a prime of W, y₂(c) the ≺-first prime of W dividing c/y₁(c). If c = h·j ∈ 𝒞_h, no prime before h divides j, so y₁(c) = h, a heavy prime. If c = r r′ j ∈ 𝒞_{rr′}, the only prime of W before r′ that can divide c is r, so y₁(c) = r, which is light, and y₂(c) = r′. So c determines its core. The weight of c is at least z_h > θ, resp. z_r + z_{r′} > θ (for r = r′ note r² | c).
(b) Such a u has at most two prime factors below p, of total weight > θ ≥ 0. Let y₁ ⪯ y₂ be those of them that lie in W (one or two, with multiplicity). If z_{y₁} > θ then u = y₁·j with no prime before y₁ dividing j, so u ∈ 𝒞_{y₁}. Otherwise y₁ is light, there must be two, z_{y₁} + z_{y₂} > θ, y₂ is light, and u = y₁ y₂ j with j divisible by no prime of W; so u ∈ 𝒞_{y₁y₂}.
(c) The elements of 𝒞_n in a set K are the n·j with j ∈ K/n divisible by no prime of Q_n. For K = [1, L] this gives z₀(ℓ_n; Q_n). For K = J, J/n contains ℓ_n consecutive positive integers and [C3] applies (if ℓ_n ≥ 1).
(d) Let N = Σ_n z₀(ℓ_n; Q_n). By (a) and (c) the left side of (H4) is at least N − Σ_n min(z₀, |Q_n| + Λ). By (a), (b), (c) the right side of (H4) is N minus the number of k ≤ L in ∪𝒞_n that are not counted on the right side of (H4); as every such k has w_{<p}(k) > θ, these are the k with no prime factor ≥ p or with Ω_{<p}(k) ≥ 3. ∎

(★) itself is **not** claimed.
