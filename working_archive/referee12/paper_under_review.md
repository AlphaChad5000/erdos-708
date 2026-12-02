# Text under review

You are asked to referee the mathematics below. Nothing in it is claimed to prove Statement (M); (M) is an unproved hypothesis.
What is claimed: Theorem G (an implication from (M)), Proposition 9.18 (equivalences), and Proposition 9.19 (an implication).

Conventions. All integers are positive unless said otherwise. v_q(n) is the exponent of the prime q in n. (y)^+ = max(y, 0).
A *window* is a set of consecutive positive integers. Φ_p(y) is the number of p-rough integers n with 1 ≤ n ≤ y (so Φ_p(y) ≥ 1 for y ≥ 1, and Φ_p(y) = 0 for y < 1).
The inequality called (H_2) is: for all weights z_q ∈ [0, 1], w(n) = Σ_q z_q v_q(n), every M ≥ 1 and every window I of M consecutive positive integers,
Σ_{k ≤ M} (w(k) − 2)^+ ≤ Σ_{b ∈ I} (w(b) − 1)^+.

---

**Notation.** p is a prime. An integer is *p-smooth* if all its prime factors are smaller than p (1 is p-smooth) and *p-rough* if all its prime factors are at least p (1 is p-rough). Every n ≥ 1 is uniquely m_p(n) · t with m_p(n) p-smooth and t p-rough; m_p(n) is the *p-smooth part* of n. P⁺(n) is the largest prime factor (P⁺(1) = 1).

**Statement (M).** For every prime p, every L ≥ 1 and every set J of L consecutive positive integers there is an injection

  φ : { u ≤ L : P⁺(u) ≥ p } → J  with  m_p(u) | φ(u) for every u.

In words: the numbers up to L that have a prime factor ≥ p can be sent to distinct elements of the window, each to a multiple of its own p-smooth part. The numbers left out are exactly the p-smooth ones. (If J has more than L elements the statement follows from the one for L consecutive elements of J.)

**Theorem G.** Assume (M). Let z_q ∈ [0, 1] for every prime q, w(n) = Σ_q z_q v_q(n) (with multiplicity), M ≥ 1 and I a set of M consecutive positive integers. Then

  Σ_{b ∈ I} (w(b) − 1)⁺ ≥ Σ_{2 ≤ k ≤ M} (w(k) − z_{P⁺(k)} − 1)⁺ ≥ Σ_{k ≤ M} (w(k) − 2)⁺.

That is, (M) implies the hinge inequality (H_2) of Section 1 in full, for every weight and with multiplicity. Only the instances of (M) with z_p > 0 are used.

*Proof.* For real s ≥ 0 and 0 ≤ z ≤ 1 put ℓ(s, z) = (s + z − 1)⁺ − (s − 1)⁺. Then 0 ≤ ℓ(s, z) ≤ z, and ℓ is non-decreasing in s (it is the length of (s, s + z] ∩ (1, ∞)).

*Step 1 (one term for each prime power).* Let n ≥ 1 have the prime factors r₁ ≤ r₂ ≤ … ≤ r_Ω, listed with multiplicity, and σ_i = z_{r_1} + … + z_{r_i}, σ₀ = 0. Then (w(n) − 1)⁺ = Σ_{i=1}^{Ω} ℓ(σ_{i−1}, z_{r_i}), because the sum telescopes and (σ₀ − 1)⁺ = 0. If r_i is the j-th copy of the prime p (1 ≤ j ≤ v_p(n)), then σ_{i−1} = w_{<p}(n) + (j − 1) z_p, where w_{<p}(n) = Σ_{q < p} z_q v_q(n). So

  (w(n) − 1)⁺ = Σ_p Σ_{j=1}^{v_p(n)} ℓ( w_{<p}(n) + (j − 1) z_p, z_p ).

*Step 2 (sum over a set).* For a finite set X of positive integers write X/p^j = {n/p^j : n ∈ X, p^j | n}. Since w_{<p}(n/p^j) = w_{<p}(n), Step 1 gives

  Σ_{n ∈ X} (w(n) − 1)⁺ = Σ_p Σ_{j ≥ 1} Σ_{c ∈ X/p^j} ℓ( w_{<p}(c) + (j − 1) z_p, z_p ).

For X = {1, …, M} the set X/p^j is {1, …, L} with L = ⌊M/p^j⌋. For X = I the set I/p^j consists of at least L consecutive positive integers.

*Step 3 (use of (M)).* Fix p and j with L = ⌊M/p^j⌋ ≥ 1 and z_p > 0, and let J be L consecutive elements of I/p^j. By (M) there is an injection φ from {u ≤ L : P⁺(u) ≥ p} into J with m_p(u) | φ(u). Then v_q(φ(u)) ≥ v_q(u) for every q < p, so w_{<p}(φ(u)) ≥ w_{<p}(u). As ℓ ≥ 0 is non-decreasing in its first argument and φ is injective,

  Σ_{c ∈ I/p^j} ℓ( w_{<p}(c) + (j − 1) z_p, z_p ) ≥ Σ_{u ≤ L, P⁺(u) ≥ p} ℓ( w_{<p}(u) + (j − 1) z_p, z_p ).

The terms of I with L = 0 or z_p = 0 are ≥ 0 and are dropped.

*Step 4 (what is left out).* Sum Step 3 over all (p, j). The right side is the sum over k ≤ M, k = p^j u, of the terms of Step 1 for k, except those with P⁺(k/p^j) < p. For k ≥ 2 with largest prime factor P and v = v_P(k), a pair (p, j) with p^j | k has P⁺(k/p^j) < p only if p = P and j = v: if p < P then P divides k/p^j, and if p = P and j < v then P divides k/P^j. So exactly one term of k is left out, the last one in the order of Step 1, and what remains is Σ_{i=1}^{Ω−1} ℓ(σ_{i−1}, z_{r_i}) = (σ_{Ω−1} − 1)⁺ = (w(k) − z_P − 1)⁺. Finally z_P ≤ 1. ∎

The term left out for k is at most min(z_{P⁺(k)}, (w(k) − 1)⁺), so the proof gives a little more: Δ(I) := Σ_{b ∈ I} (w(b) − 1)⁺ − Σ_{k ≤ M} (w(k) − 2)⁺ ≥ Σ_{2 ≤ k ≤ M} [ min(1, (w(k) − 1)⁺) − min(z_{P⁺(k)}, (w(k) − 1)⁺) ] ≥ 0.

---

**Proposition 9.18 (equivalent forms of (M)).** Fix p. Call a set 𝒰 of p-smooth numbers an *up-set* if it contains every p-smooth multiple of each of its elements. For a set K of integers let Z_p(K) be the number of its p-rough elements, and J/d = {b/d : b ∈ J, d | b}. The following are equivalent.

 (a) (M) for the prime p, for all L and all windows J of length L.
 (b) For every L, every window J of length L and every up-set 𝒰: #{b ∈ J : m_p(b) ∈ 𝒰} ≥ #{n ≤ L : m_p(n) ∈ 𝒰} − #(𝒰 ∩ [1, L]).
 (c) The same inequality written with rough numbers: Σ_{d ∈ 𝒰} [ Φ_p(⌊L/d⌋) − Z_p(J/d) ] ≤ #(𝒰 ∩ [1, L]).
 (d) For every set G of p-smooth numbers, with 𝓜 the set of all multiples of elements of G and A(t) = #{n ≤ t : n ∈ 𝓜}: A(a + b) ≥ A(a) + A(b) − #{n ≤ min(a, b) : n ∈ 𝓜, n p-smooth} for all integers a, b ≥ 0.

*Proof.* (a) ⟺ (b) is Hall's theorem. A source u can go to b exactly when m_p(u) | b, that is when m_p(u) | m_p(b). The neighbours of a set of sources depend only on the set of their smooth parts, and they are the b with m_p(b) in the up-set 𝒰 generated by these; the largest set of sources with these neighbours consists of all u ≤ L with P⁺(u) ≥ p and m_p(u) ∈ 𝒰, and their number is the right side of (b), since the n ≤ L with m_p(n) ∈ 𝒰 that are not sources are the p-smooth n, for which m_p(n) = n. (b) ⟺ (c): the b ∈ J with m_p(b) = d are d times the p-rough elements of J/d, and the n ≤ L with m_p(n) = d are d times the p-rough numbers up to L/d. (b) ⟺ (d): n is a multiple of an element of the up-set 𝒰 generated by G exactly when m_p(n) ∈ 𝒰, so for J = {a + 1, …, a + b} statement (b) reads A(a + b) − A(a) ≥ A(b) − #{n ≤ b : n ∈ 𝓜, n p-smooth}; exchanging the roles of a and b gives the same with a in the last term, and the larger of the two lower bounds is (d). ∎

---

**An induction on the prime p, and where it stops.** Let q < p be consecutive primes, so m_p(n) = q^{v_q(n)} m_q(n). Write S_p(L) = {u ≤ L : P⁺(u) ≥ p} for the sources of (M) and W_p(L) for the p-smooth numbers up to L. Consider the following strengthening of (M), for a prime p, a length L and a window J.

**Statement (EX).** There are an injection φ : S_p(L) → J with m_p(u) | φ(u) for every u, and an injection ψ from the set N of those u with m_p(φ(u)) ≠ m_p(u) into W_p(L), such that m_p(φ(u)) | ψ(u) for u ∈ N.

In words: every source lands on a host with exactly its own p-smooth part, except that some sources land on a host with a larger p-smooth part, and each of those is given its own p-smooth number up to L (a *licence*) that is a multiple of the host's p-smooth part.

**Proposition 9.19.** Let q < p be consecutive primes, L ≥ q, and J a window of length L. Suppose (M) holds for the prime q, the length L and the window J, and (EX) holds for the prime p, the length L₁ = ⌊L/q⌋ and L₁ consecutive elements of J/q. Then (M) holds for the prime p, the length L and the window J.

*Proof.* Let φ₀ : S_q(L) → J be the injection for q, and φ₁, ψ₁, N₁ the data of (EX) for L₁, with values in J₁ ⊆ J/q. Sources divisible by q: they are the q·u₁ with u₁ ∈ S_p(L₁); put φ(q u₁) = q φ₁(u₁). Then m_p(q u₁) = q m_p(u₁) divides φ(q u₁). Let O be the set of these hosts. Define θ : O → {1, …, L} by θ(q φ₁(u₁)) = q u₁ if u₁ ∉ N₁ and θ(q φ₁(u₁)) = q ψ₁(u₁) if u₁ ∈ N₁. It is injective (the two kinds of values are q times a source and q times a p-smooth number), its values are multiples of q, hence lie in S_q(L), and

  m_q(h) | m_q(θ(h)) for every h ∈ O:

if u₁ ∉ N₁ then m_p(φ₁(u₁)) = m_p(u₁), so m_q(h) = m_q(u₁) = m_q(q u₁); if u₁ ∈ N₁ then m_p(φ₁(u₁)) divides ψ₁(u₁), so m_q(h) divides m_q(q ψ₁(u₁)).

Sources not divisible by q: let u be one of them; it lies in S_q(L). Put v₀ = u and, as long as φ₀(v_i) ∈ O, v_{i+1} = θ(φ₀(v_i)). The map θ ∘ φ₀ is injective where it is defined and its values are multiples of q, so u is not one of its values, the v_i are distinct, and the sequence ends at some v_k with φ₀(v_k) ∉ O. Put φ(u) = φ₀(v_k). Along the sequence m_q(v_i) | m_q(φ₀(v_i)) | m_q(v_{i+1}), so m_p(u) = m_q(u) divides φ(u). The values on sources divisible by q lie in O and are distinct; the values on the other sources lie outside O, and two of them can only agree if the two sequences end at the same v_k, and then, going back along the injective map, the two sequences are equal. ∎
