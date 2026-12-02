# Text under review

You are asked to referee **Part B**: Lemmas 9.7, 9.8, 9.9, Proposition 9.10, Theorem C (both cases), the three Remarks, and the paragraphs "What Proposition 9.10 gives in general" and "What is still missing". Part A is earlier material that Part B relies on (it has been checked before, but check that it is used correctly).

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

## Part B. The claims under review (Section 9.6 of the source)

**Notation.** P is a finite set of primes (primes above M do not matter: removing them does not change the left side of (H_2[P]) and can only lower the right side). ω = ω_P. For a window I of M consecutive positive integers,

  Δ(I; P) = Σ_{b ∈ I} (ω(b) − 1)⁺ − Σ_{k ≤ M} (ω(k) − 2)⁺.

By Lemma 9.2, Δ(I; P) ≥ 0 implies (H_2[P]) for I. For a set R of primes and L ≥ 0 let z₀(L; R), z₁(L; R), z₂(L; R) be the numbers of u ≤ L divisible by exactly 0, exactly 1, at least 2 distinct primes of R. For a finite set J of integers let Z(J; R) be the number of its elements divisible by no prime of R. For d ≥ 1 let I/d = {b/d : b ∈ I, d | b}, a set of N(d) ≥ ⌊M/d⌋ consecutive integers. For q < p in P put L_{qp} = ⌊M/(qp)⌋, P_{<q} = {r ∈ P : r < q} and n_q = |P_{<q}|.

**Lemma 9.7 (two levels).** Δ(I; P) = Σ_{q < p in P} [ Z(I/(qp); P_{<q}) − z₁(L_{qp}; P_{<q}) ].

*Proof.* Let b ∈ I have the primes q₁ < … < q_t from P, t ≥ 2. Given qp | b, the cofactor b/(qp) is divisible by no prime of P below q exactly when q = q₁. So b is counted in Z(I/(qp); P_{<q}) for the t − 1 pairs (q₁, q_j), j ≥ 2, and for no others. Let k ≤ M have the primes q₁ < … < q_t from P. Given qp | k, exactly one prime of P below q divides k/(qp) exactly when q = q₂. So k = qp·u is counted in z₁(L_{qp}; P_{<q}) for the pairs (q₂, q_j), j ≥ 3: that is (t − 2)⁺ pairs; and every u ≤ L_{qp} counted there arises from k = qpu ≤ M. ∎

**Lemma 9.8.** Let J be a set of L ≥ 1 consecutive positive integers and Q a finite set of primes. Then

  Z(J; Q) = z₀(L; Q) − z₂(L; Q) − E₁(J; Q) + Δ(J; Q),

where E₁(J; Q) = Σ_{r ∈ Q} (N_J(r) − ⌊L/r⌋) is the number of primes of Q with one more multiple in J than in [1, L]; 0 ≤ E₁(J; Q) ≤ |Q|.

*Proof.* Z(J; Q) = L − #{j ∈ J : ω_Q(j) ≥ 1} = L − Σ_{j ∈ J} ω_Q(j) + Σ_{j ∈ J} (ω_Q(j) − 1)⁺. Here Σ_{j ∈ J} ω_Q(j) = Σ_{r ∈ Q} N_J(r) = Σ_{u ≤ L} ω_Q(u) + E₁, and Σ_{j ∈ J} (ω_Q(j) − 1)⁺ = Δ(J; Q) + Σ_{u ≤ L} (ω_Q(u) − 2)⁺. So Z(J; Q) = Σ_{u ≤ L} [1 − ω_Q(u) + (ω_Q(u) − 2)⁺] − E₁ + Δ(J; Q), and 1 − t + (t − 2)⁺ is 1, 0, −1 for t = 0, t = 1, t ≥ 2. ∎

**Lemma 9.9.** Σ_{q < p} (2 z₀(L_{qp}; P_{<q}) − L_{qp}) = Σ_{q < p} L_{qp} − Σ_{k ≤ M, ω(k) ≥ 1} (ω(k) − 1)(ω(k) − 2).

*Proof.* Let k ≤ M have t ≥ 1 primes from P, q₁ < … < q_t. It is counted in L_{qp} (as k = qp·u with u ≤ L_{qp}) for each of its C(t, 2) pairs, and in z₀(L_{qp}; P_{<q}) exactly for the t − 1 pairs with q = q₁. So it contributes 2(t − 1) − C(t, 2) on the left and C(t, 2) − (t − 1)(t − 2) on the right, and both equal (t − 1)(4 − t)/2. ∎

**Proposition 9.10 (the inductive bound).** Let 𝒫 be a family of finite sets of primes that contains P_{<q} whenever it contains P and q ∈ P. Let M ≥ 1 and suppose Δ(J; Q) ≥ 0 for every Q ∈ 𝒫 and every window J of fewer than M consecutive positive integers. Let P ∈ 𝒫. Split the pairs q < p in P with L_{qp} ≥ 1 into two sets 𝒢 and 𝒢′ in any way, and let s(q, p) ≥ 0 be any numbers on these pairs with Σ s(q, p) = Σ_{k ≤ M, ω(k) ≥ 1} (ω(k) − 1)(ω(k) − 2). Then for every window I of length M,

  Δ(I; P) ≥ Σ_{(q,p) ∈ 𝒢} (L_{qp} − n_q − s(q, p)) + Σ_{(q,p) ∈ 𝒢′} (L_{qp} − d(q, p) − s(q, p)),

where d(q, p) = z₀(L_{qp}; P_{<q}) − z₂(L_{qp}; P_{<q}).

*Proof.* By Lemma 9.7, Δ(I; P) = Σ_{q < p} c(q, p) with c(q, p) = Z(I/(qp); P_{<q}) − z₁(L_{qp}; P_{<q}). A pair with L_{qp} = 0 has c ≥ 0. Let L = L_{qp} ≥ 1 and Q = P_{<q}. Trivially c(q, p) ≥ −z₁(L; Q). Also I/(qp) contains a set J of exactly L consecutive integers, L < M and Q ∈ 𝒫, so by Lemma 9.8 and the hypothesis

  Z(I/(qp); Q) ≥ Z(J; Q) ≥ z₀(L; Q) − z₂(L; Q) − n_q,

and therefore c(q, p) ≥ z₀ − z₂ − z₁ − n_q = 2z₀(L; Q) − L − n_q. Use this on 𝒢 and the trivial bound on 𝒢′, and write −z₁ = (2z₀ − L) − (z₀ − z₂):

  Δ(I; P) ≥ Σ_{𝒢 ∪ 𝒢′} (2z₀(L_{qp}; P_{<q}) − L_{qp}) − Σ_𝒢 n_q − Σ_{𝒢′} d(q, p).

By Lemma 9.9 (pairs with L_{qp} = 0 contribute nothing to either side of it) the first sum equals Σ (L_{qp} − s(q, p)). ∎

**Theorem C.** Let P be a finite set of primes with smallest element p₁, and λ = Σ_{p ∈ P} 1/p. Suppose that

 (a) λ − 1/p₁ ≤ 1, or
 (b) (2/3)(λ − 1/q) + n_q/q ≤ 1 for every q ∈ P.

Then Δ(I; P) ≥ 0, and hence (H_2[P]) holds, for every M ≥ 1 and every window I of M consecutive positive integers. In particular this is so whenever Σ_{p ∈ P} 1/p ≤ 1.

*Proof.* Let 𝒫 be the family of all finite sets of primes satisfying (a), or the family of those satisfying (b), together with the empty set. Each family contains P_{<q} with P: in case (a) P_{<q} is empty or has the same smallest element and a smaller sum; in case (b) λ decreases and the numbers n_r for r < q do not change. Δ(J; ∅) = 0. We prove Δ(I; P) ≥ 0 for all P ∈ 𝒫 by induction on M, using Proposition 9.10 with 𝒢 = {(q, p) : L_{qp} ≥ q} and 𝒢′ = {(q, p) : 1 ≤ L_{qp} < q}. It suffices to show that every term of the bound is non-negative. Write L = L_{qp}.

*Case (a).* Let s(q, p) be the sum of ω(k) − 2 over the k ≤ M that have q as their smallest prime from P and are divisible by p. A number k with t ≥ 2 primes q₁ < … < q_t is counted for the t − 1 pairs (q₁, q_j), so the total is Σ (t − 1)(t − 2) as required. Each unit of s(q, p) is a pair (k, r) with r a prime of P dividing k other than q and p; then r > q and qpr | k, so

  s(q, p) ≤ Σ_{r ∈ P, r > q, r ≠ p} ⌊L/r⌋.

If (q, p) ∈ 𝒢′, then L < q < r for all these r, so s(q, p) = 0 and the term is L − d(q, p) ≥ 0 (because d ≤ z₀ ≤ L). If (q, p) ∈ 𝒢 and q is the i-th smallest element of P, then n_q = i − 1 ≤ L(i − 1)/q ≤ L Σ_{j=2}^{i} 1/p_j, since L ≥ q and each of these i − 1 terms 1/p_j is at least 1/q. Hence n_q + s(q, p) ≤ L(λ − 1/p₁ − 1/p) < L.

*Case (b).* Let s(q, p) be the sum of 2(ω(k) − 2)/ω(k) over the k ≤ M divisible by qp with ω(k) ≥ 3. A number with t ≥ 3 primes contributes 2(t − 2)/t to each of its C(t, 2) pairs, in total (t − 1)(t − 2). Since 2/ω(k) ≤ 2/3,

  s(q, p) ≤ (2/3) Σ_{r ∈ P, r ≠ q, p} ⌊L/r⌋ ≤ (2/3) L (λ − 1/q − 1/p).

If (q, p) ∈ 𝒢, then n_q ≤ L n_q/q, so L − n_q − s(q, p) ≥ L [1 − n_q/q − (2/3)(λ − 1/q)] ≥ 0 by (b). If (q, p) ∈ 𝒢′, every u ≤ L is smaller than q, so the primes of P dividing k = qpu are q, p and the w(u) = ω_{P_{<q}}(u) primes of P_{<q} dividing u. Thus s(q, p) = Σ_{u ≤ L, w(u) ≥ 1} 2w(u)/(2 + w(u)), while L − d(q, p) = z₁ + 2z₂ = Σ_{u ≤ L} min(w(u), 2), and 2w/(2 + w) ≤ min(w, 2) for w ≥ 1. ∎

**Remarks.**

* Condition (a) says that the reciprocals of the primes of P other than the smallest sum to at most 1. It holds for the set of all primes up to 23 (the sum from 3 to 23 is 0.99896), which is the set for which the pair-by-pair inequality of 9.3 fails. So the induction is genuinely stronger than Theorem A, whose range it doubles.
* Condition (b) allows Σ 1/p up to 3/2 when the primes are so large or so sparse that n_q/q is negligible. For a set of primes all at least 11, n_q/q is at most 0.2212, so (b) holds when Σ 1/p ≤ 1.16; for the consecutive primes from 11 on it holds up to the prime 3,251, where Σ 1/p = 1.177.
* Theorem B is not needed for this: the bound used in Proposition 9.10 is at least as strong as the union bound behind condition (S), because z₀ − z₂ ≥ L − Σ_r ⌊L/r⌋.

**What Proposition 9.10 gives in general.** Take 𝒫 to be the family of all finite sets of primes. By induction on M, (H_2) holds for all 0/1 weights provided that for every M and every finite P

  z₂(M; P) ≥ z₀(M; P)  or  the bound of Proposition 9.10 is non-negative for some choice of 𝒢 and s.

Both alternatives are statements about the integers up to M, and no property has to be inherited by the smaller instances, because the induction runs over all sets at once. In the Poisson model the first alternative holds for λ ≥ 1.146 and the second for λ ≤ about 2.5.

**What is still missing.** A proof of that dichotomy for all P. Theorem C gives the second alternative for Σ_{p ≠ p₁} 1/p ≤ 1 and under (b); Section 9.5 gives the first under the explicit condition T₁ − T₂/3 ≥ M and its relatives. The sets in between are, for example, all primes in a band (a, b] with a ≥ 7 and Σ 1/p between about 1.17 and 1.27. And nothing here applies to weights strictly between 0 and 1.
