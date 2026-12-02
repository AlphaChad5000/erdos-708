# Text under review

You are asked to referee **Part C**: Lemma 9.11, the definition of the loss, Theorem D, Lemma 9.12, Lemma 9.13 and Theorem E. Parts A and B are earlier material that Part C relies on; they have been checked before, but you should check them again to the extent that Part C depends on them, and check that they are used correctly.

## Setting

M ≥ 1 is an integer, x ≥ 0, and I = {x+1, …, x+M} is a *window* of M consecutive positive integers. P is a set of primes. ω_P(m) and Ω_P(m) are the numbers of prime factors of m that lie in P, counted without and with multiplicity. t⁺ = max(t, 0), [·] is 1 if the statement inside holds and 0 otherwise, and N(d) or N_I(d) is the number of multiples of d in I.

## Part A. Lemmas 9.1 and 9.2 (earlier material)


Let P be a set of primes and let ω_P(m), Ω_P(m) be the number of prime factors of m in P without and with multiplicity. The hinge inequality (H_2) for the weight z_p = 1 on P and 0 elsewhere is

  (H_2[P])  Σ_{k ≤ M} (Ω_P(k) − 2)⁺ ≤ Σ_{b ∈ I} (Ω_P(b) − 1)⁺  for every M and every window I of M consecutive positive integers.


Fix M and I. Write N(d) for the number of multiples of d in I and ε_d = N(d) − ⌊M/d⌋ ∈ {0, 1}. Let S(I) be the number of b ∈ I with no prime factor in P, and S₀, S₁, S₂ the number of k ≤ M with Ω_P(k) = 0, = 1, ≥ 2. Put E = Σ_{p ∈ P} Σ_{j ≥ 1} ε_{p^j} (a finite sum) and E₁ = Σ_{p ∈ P} ε_p.

**Lemma 9.1 (identity).** Σ_{b ∈ I} (Ω_P(b) − 1)⁺ − Σ_{k ≤ M} (Ω_P(k) − 2)⁺ = E + S(I) − S₀ + S₂.

*Proof.* Σ_{b ∈ I} Ω_P(b) = Σ_{p, j} N(p^j) and Σ_{k ≤ M} Ω_P(k) = Σ_{p, j} ⌊M/p^j⌋, so the two differ by E. For an integer t ≥ 0, (t − 1)⁺ = t − [t ≥ 1] and (t − 2)⁺ = t − 2[t ≥ 2] − [t = 1]. Hence the left side equals E − (M − S(I)) + 2S₂ + S₁, and M = S₀ + S₁ + S₂. ∎

So (H_2[P]) for the window I says exactly

  S(I) ≥ S₀ − S₂ − E:

*a window contains at least as many integers free of P as the initial segment does, minus the number of k ≤ M with two or more prime factors in P counted with multiplicity, minus the number of prime powers of P that have an extra multiple in the window.* It is a lower-bound sieve statement for an arbitrary set of primes in an arbitrary interval.

**Corollary 9.1 (thick sets).** If S₂ ≥ S₀, then (H_2[P]) holds for every window of length M. (This is the 0/1 case of the "affine certificate" remark in Chen's repository.) Every set P that contains 2, 3 and 5 has S₂ ≥ S₀ for every M ≥ 4 (checked by the referee: by computation for M ≤ 60,000, and beyond that from S₀ ≤ 4M/15 + 8 and S₂ ≥ 412·⌊M/900⌋ for P = {2, 3, 5}, since adding primes lowers S₀ and raises S₂). This is why the weight Ω itself is harmless.

**Lemma 9.2.** Σ_{b ∈ I} (Ω_P(b) − 1)⁺ − Σ_{k ≤ M} (Ω_P(k) − 2)⁺ ≥ Σ_{b ∈ I} (ω_P(b) − 1)⁺ − Σ_{k ≤ M} (ω_P(k) − 2)⁺.

*Proof.* Σ_{b ∈ I} ω_P(b) = Σ_p N(p), so S(I) = M − Σ_p N(p) + Σ_{b ∈ I} (ω_P(b) − 1)⁺ = M − Σ_{k ≤ M} ω_P(k) − E₁ + Σ_{b ∈ I} (ω_P(b) − 1)⁺. Insert this into Lemma 9.1 and use M − S₀ + S₂ = S₁ + 2S₂ = Σ_{k ≤ M} min(Ω_P(k), 2): the left side equals (E − E₁) + Σ_{b ∈ I} (ω_P(b) − 1)⁺ − Σ_{k ≤ M} [ω_P(k) − min(Ω_P(k), 2)]. Now E ≥ E₁, and ω_P(k) − min(Ω_P(k), 2) ≤ (ω_P(k) − 2)⁺ (if ω_P(k) ≥ 2 both sides are ω_P(k) − 2; otherwise the left side is ≤ 0). ∎

## Part B. Notation and Lemmas 9.7 and 9.8 (earlier material)

**Notation.** P is a finite set of primes (primes above M do not matter: removing them does not change the left side of (H_2[P]) and can only lower the right side). ω = ω_P. For a window I of M consecutive positive integers,

  Δ(I; P) = Σ_{b ∈ I} (ω(b) − 1)⁺ − Σ_{k ≤ M} (ω(k) − 2)⁺.

By Lemma 9.2, Δ(I; P) ≥ 0 implies (H_2[P]) for I. For a set R of primes and L ≥ 0 let z₀(L; R), z₁(L; R), z₂(L; R) be the numbers of u ≤ L divisible by exactly 0, exactly 1, at least 2 distinct primes of R. For a finite set J of integers let Z(J; R) be the number of its elements divisible by no prime of R. For d ≥ 1 let I/d = {b/d : b ∈ I, d | b}, a set of N(d) ≥ ⌊M/d⌋ consecutive integers. For q < p in P put L_{qp} = ⌊M/(qp)⌋, P_{<q} = {r ∈ P : r < q} and n_q = |P_{<q}|.

**Lemma 9.7 (two levels).** Δ(I; P) = Σ_{q < p in P} [ Z(I/(qp); P_{<q}) − z₁(L_{qp}; P_{<q}) ].

*Proof.* Numbers with at most one prime from P lie in no I/(qp) and are counted in no z₁(L_{qp}; P_{<q}); they contribute 0 to both sides. Let b ∈ I have the primes q₁ < … < q_t from P, t ≥ 2. Given qp | b, the cofactor b/(qp) is divisible by no prime of P below q exactly when q = q₁. So b is counted in Z(I/(qp); P_{<q}) for the t − 1 pairs (q₁, q_j), j ≥ 2, and for no others. Let k ≤ M have the primes q₁ < … < q_t from P. Given qp | k, exactly one prime of P below q divides k/(qp) exactly when q = q₂. So k = qp·u is counted in z₁(L_{qp}; P_{<q}) for the pairs (q₂, q_j), j ≥ 3: that is (t − 2)⁺ pairs; and every u ≤ L_{qp} counted there arises from k = qpu ≤ M. ∎

**Lemma 9.8.** Let J be a set of L ≥ 1 consecutive positive integers and Q a finite set of primes. Then

  Z(J; Q) = z₀(L; Q) − z₂(L; Q) − E₁(J; Q) + Δ(J; Q),

where E₁(J; Q) = Σ_{r ∈ Q} (N_J(r) − ⌊L/r⌋) is the number of primes of Q with one more multiple in J than in [1, L]; 0 ≤ E₁(J; Q) ≤ |Q|.

*Proof.* Z(J; Q) = L − #{j ∈ J : ω_Q(j) ≥ 1} = L − Σ_{j ∈ J} ω_Q(j) + Σ_{j ∈ J} (ω_Q(j) − 1)⁺. Here Σ_{j ∈ J} ω_Q(j) = Σ_{r ∈ Q} N_J(r) = Σ_{u ≤ L} ω_Q(u) + E₁, and Σ_{j ∈ J} (ω_Q(j) − 1)⁺ = Δ(J; Q) + Σ_{u ≤ L} (ω_Q(u) − 2)⁺. So Z(J; Q) = Σ_{u ≤ L} [1 − ω_Q(u) + (ω_Q(u) − 2)⁺] − E₁ + Δ(J; Q), and 1 − t + (t − 2)⁺ is 1, 0, −1 for t = 0, t = 1, t ≥ 2. ∎

## Part C. The claims under review

The induction of 9.6 loses because its hypothesis for the shorter windows is only "Δ ≥ 0". Here the hypothesis is the lower bound itself. Then the loss of a pair (q, p) is at most the number n_q of smaller primes plus the loss of the shorter instance, and the total loss can be counted exactly: it is at most the number of k ≤ M with two or more primes from P. This gives the 0/1 case for every set of primes, with no condition on the set and no case distinction. The notation is that of 9.6.

**Lemma 9.11.** Σ_{q < p} z₀(L_{qp}; P_{<q}) = Σ_{k ≤ M} (ω(k) − 1)⁺ and Σ_{q < p} z₁(L_{qp}; P_{<q}) = Σ_{k ≤ M} (ω(k) − 2)⁺. Hence

  Σ_{q < p} [ z₀(L_{qp}; P_{<q}) − z₁(L_{qp}; P_{<q}) ] = z₂(M; P).

*Proof.* For a pair q < p the map u ↦ k = qpu is a bijection from the integers u ≤ L_{qp} onto the multiples of qp up to M, and a prime r < q divides u exactly when it divides k. So u is counted in z₀(L_{qp}; P_{<q}) exactly when q is the smallest prime of P dividing k. A number k ≤ M with the primes q₁ < … < q_t from P is therefore counted for the pairs (q₁, q_j), j ≥ 2, which is (t − 1)⁺ pairs. The second identity was shown in the proof of Lemma 9.7. The difference of (t − 1)⁺ and (t − 2)⁺ is 1 if t ≥ 2 and 0 otherwise. ∎

**Definition (the loss).** For an integer M ≥ 0 and a finite set P of primes define Λ(M; P) by recursion on M:

  Λ(M; P) = Σ_{q < p in P, L_{qp} ≥ 1} min( z₀(L_{qp}; P_{<q}),  n_q + Λ(L_{qp}; P_{<q}) ).

The recursion is well founded because L_{qp} ≤ M/6 < M. The sum is empty, and Λ = 0, when no two primes of P have product ≤ M; in particular Λ(M; ∅) = 0. A pair whose smaller prime q is the smallest prime of P contributes 0, because then n_q = 0 and P_{<q} = ∅.

**Theorem D.** For every finite set P of primes, every M ≥ 1 and every window I of M consecutive positive integers,

  Δ(I; P) ≥ z₂(M; P) − Λ(M; P).

*Proof.* By induction on M. Let M ≥ 1 and suppose the statement holds for all smaller lengths, for all finite sets of primes and all windows. By Lemma 9.7, Δ(I; P) = Σ_{q < p} c(q, p) with c(q, p) = Z(I/(qp); P_{<q}) − z₁(L_{qp}; P_{<q}). A pair with L_{qp} = 0 has z₁ = 0 and c ≥ 0. Let L = L_{qp} ≥ 1 and Q = P_{<q}.

First, c(q, p) ≥ −z₁(L; Q), because Z ≥ 0.

Second, I/(qp) consists of at least L consecutive positive integers; let J be L consecutive ones among them. Since L < M the induction hypothesis gives Δ(J; Q) ≥ z₂(L; Q) − Λ(L; Q). By Lemma 9.8 and E₁(J; Q) ≤ |Q| = n_q,

  Z(I/(qp); Q) ≥ Z(J; Q) = z₀(L; Q) − z₂(L; Q) − E₁(J; Q) + Δ(J; Q) ≥ z₀(L; Q) − n_q − Λ(L; Q),

so c(q, p) ≥ z₀(L; Q) − z₁(L; Q) − (n_q + Λ(L; Q)).

The larger of the two lower bounds is z₀(L; Q) − z₁(L; Q) − min(z₀(L; Q), n_q + Λ(L; Q)). Summing over the pairs with L_{qp} ≥ 1 and using Lemma 9.11 (pairs with L_{qp} = 0 contribute nothing to its sums) gives Δ(I; P) ≥ z₂(M; P) − Λ(M; P). No separate base case is needed: when no pair has L_{qp} ≥ 1 the argument uses no hypothesis and gives Δ ≥ 0 = z₂ − Λ. ∎

In words: every window of length L contains at least z₀(L; Q) − |Q| − Λ(L; Q) integers free of Q.

**Lemma 9.12 (unrolling the recursion).** For a set D ⊆ P with an even number |D| ≥ 2 of elements and ∏D ≤ M put r_D = min D, L_D = ⌊M/∏D⌋ and

  m_D = min( n_{r_D}, z₀(L_D; P_{<r_D}) ),

and let U(M; P) be the sum of m_D over all such D. Then Λ(M; P) ≤ U(M; P).

*Proof.* First, U satisfies U(M; P) = Σ_{q < p, L_{qp} ≥ 1} [ min(n_q, z₀(L_{qp}; P_{<q})) + U(L_{qp}; P_{<q}) ]. Indeed, let p > q be the two largest elements of D and D′ = D ∖ {q, p} ⊆ P_{<q}; ∏D ≤ M forces L_{qp} ≥ 1. If D′ = ∅ then m_D is the first term. If D′ ≠ ∅ then |D′| is even and ≥ 2, min D′ = r_D, ∏D ≤ M is equivalent to ∏D′ ≤ L_{qp}, ⌊L_{qp}/∏D′⌋ = ⌊M/∏D⌋, and the primes of P_{<q} below r_D are the primes of P below r_D; so m_D is the term of D′ in U(L_{qp}; P_{<q}). Conversely every pair with L_{qp} ≥ 1 and every admissible D′ ⊆ P_{<q} arise exactly once. Now Λ ≤ U follows by induction on M from min(a, b + c) ≤ min(a, b) + c for c ≥ 0:

  Λ(M; P) ≤ Σ [ min(z₀(L_{qp}; P_{<q}), n_q) + Λ(L_{qp}; P_{<q}) ] ≤ Σ [ min(z₀(L_{qp}; P_{<q}), n_q) + U(L_{qp}; P_{<q}) ] = U(M; P). ∎

**Lemma 9.13 (counting the loss).** U(M; P) ≤ z₂(M; P).

*Proof.* We construct an injection from the set of pairs (D, i), D as in Lemma 9.12 and 1 ≤ i ≤ m_D, into the set of k ≤ M with ω(k) ≥ 2. For D as in Lemma 9.12 let

  V(D) = { u : 1 ≤ u ≤ L_D, every prime factor of u is smaller than r_D, and at most one prime of P divides u }.

*V(D) has at least m_D elements.* If L_D < r_D, every u ≤ L_D has all its prime factors below r_D, and the primes of P dividing it lie in P_{<r_D}; so V(D) contains every u ≤ L_D free of P_{<r_D}, and |V(D)| ≥ z₀(L_D; P_{<r_D}) ≥ m_D. If L_D ≥ r_D, then V(D) contains 1 and the n_{r_D} primes of P below r_D (each is at most L_D, is its own only prime factor, and is divisible by exactly one prime of P); so |V(D)| ≥ n_{r_D} + 1 > m_D.

*The map.* Let v₁ < v₂ < … be the elements of V(D) and send (D, i) to k = ∏D · v_i. Then k ≤ ∏D · L_D ≤ M, and k is divisible by the |D| ≥ 2 primes of D, so ω(k) ≥ 2.

*It is injective.* Let k = ∏D · v with v ∈ V(D). All prime factors of v are smaller than min D, so the prime factors of k that are ≥ min D are exactly the elements of D, each with multiplicity one; in other words, the |D| largest prime factors of k, counted with multiplicity, are the elements of D. Suppose also k = ∏D′ · v′ with v′ ∈ V(D′). If |D′| = |D| then D′ = D (both are the |D| largest prime factors of k), hence v′ = v and the indices agree. If |D′| > |D|, then D consists of the |D| largest elements of D′, and D′ ∖ D consists of at least two primes of P, all of which divide k/∏D = v. That contradicts "at most one prime of P divides v". ∎

**Theorem E.** For every set P of primes, every M ≥ 1 and every window I of M consecutive positive integers,

  Σ_{b ∈ I} (ω_P(b) − 1)⁺ − Σ_{k ≤ M} (ω_P(k) − 2)⁺ ≥ z₂(M; P) − Λ(M; P) ≥ z₂(M; P) − U(M; P) ≥ 0,

and therefore (H_2[P]) holds. That is: **the hinge inequality with threshold 2 holds for every weight with all z_p ∈ {0, 1}.**

*Proof.* For finite P this is Theorem D, Lemma 9.12 and Lemma 9.13, followed by Lemma 9.2. For infinite P apply the finite case to the primes of P up to M: the primes above M divide no k ≤ M, so removing them changes neither Σ_{k ≤ M} (Ω_P(k) − 2)⁺ nor z₂, Λ, U, and can only lower the left side of the inequality (and Σ_{b ∈ I} (Ω_P(b) − 1)⁺). ∎
