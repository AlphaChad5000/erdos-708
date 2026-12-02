# Text under review

You are asked to referee everything below: Lemmas 9.14 and 9.15, the definition of the two-sided losses, Proposition 9.16, Theorem F, the statements of Conjectures 1 to 3, Proposition 9.17, the paragraph after it, and the four remarks at the end.

## Background (not under review, but stated so that the text is self-contained)

M ≥ 1 is an integer and a *window* is a set of consecutive positive integers; I is a window of length M. t⁺ = max(t, 0), and [·] is 1 if the statement inside holds and 0 otherwise. v_p(n) is the exponent of the prime p in n.

The *hinge inequality* (H_2) says: for all weights z_p ∈ [0, 1] on the primes, with W(n) = Σ_p z_p v_p(n), every M and every window I of length M,  Σ_{k ≤ M} (W(k) − 2)⁺ ≤ Σ_{b ∈ I} (W(b) − 1)⁺.

The following earlier results may be used; they have been checked before. For a finite set Q of primes and an integer L ≥ 0 let z₀(L; Q) be the number of u ≤ L divisible by no prime of Q, z₂(L; Q) the number divisible by at least two, n_q = |Q_{<q}|, and define Λ(L; Q) by recursion: Λ(L; Q) = Σ_{q < p in Q, ⌊L/(qp)⌋ ≥ 1} min( z₀(⌊L/(qp)⌋; Q_{<q}), n_q + Λ(⌊L/(qp)⌋; Q_{<q}) ).

* **Theorem D.** For every window J of length L and every finite Q, Σ_{b ∈ J} (ω_Q(b) − 1)⁺ − Σ_{k ≤ L} (ω_Q(k) − 2)⁺ ≥ z₂(L; Q) − Λ(L; Q), where ω_Q counts the distinct primes of Q dividing a number. Equivalently: every window of length L contains at least z₀(L; Q) − |Q| − Λ(L; Q) integers free of Q.
* **Lemmas 9.12 and 9.13.** Λ(L; Q) ≤ z₂(L; Q); more precisely Λ(L; Q) is at most the number of k ≤ L whose two largest prime factors (counted with multiplicity) are distinct primes of Q.
* **Theorem E.** Hence (H_2) holds whenever all z_p ∈ {0, 1}.
* **Section 6** of the source considers the graph k ~ b iff k/gcd(k, b) is 1 or a prime; a matching of {2, …, M} into a window in this graph does not always exist (it fails at M = 3241 because a window can contain more than π(M) + 1 integers free of primes ≤ M/2).

## The text

**Setting.** P is a finite set of primes and z_p ∈ (0, 1] for p ∈ P (primes of weight 0 are left out). In this subsection the weight is taken **without multiplicity**: w(n) = Σ_{p ∈ P, p | n} z_p. (The inequality (H_2) of Section 2 is for Σ_p z_p v_p(n). For 0/1 weights Lemma 9.2 passes from one to the other; for fractional weights its proof does not work, see the last remark.) For Q ⊆ P write w_Q(n) = Σ_{q ∈ Q, q | n} z_q and Q_{<q} = {r ∈ Q : r < q}. For a finite set J of positive integers and a real τ ≥ 0 let

  N_J(τ; Q) = #{v ∈ J : w_Q(v) > τ},  N_L(τ; Q) = N_{{1, …, L}}(τ; Q),

and put Δ_z(I) = Σ_{b ∈ I} (w(b) − 1)⁺ − Σ_{k ≤ M} (w(k) − 2)⁺ for a window I of length M. As before J/q = {v/q : v ∈ J, q | v} and L_p = ⌊M/p⌋.

**Lemma 9.14 (the prime at which the weight passes τ).** For every finite set J of positive integers and every τ ≥ 0,

  N_J(τ; Q) = Σ_{q ∈ Q} #{v ∈ J/q : τ − z_q < w_{Q_{<q}}(v) ≤ τ}.

*Proof.* Let v₀ ∈ J have the primes q₁ < … < q_m from Q, and s_i = z_{q_1} + … + z_{q_i}. If w_Q(v₀) = s_m > τ there is exactly one i with s_{i−1} ≤ τ < s_i, and otherwise none. For q = q_i and v = v₀/q the primes of Q_{<q} dividing v are q₁, …, q_{i−1} (a prime r < q divides v₀ if and only if it divides v₀/q), so w_{Q_{<q}}(v) = s_{i−1}, and the condition τ − z_q < s_{i−1} ≤ τ is the condition s_{i−1} ≤ τ < s_i. ∎

For J = {1, …, L} the set J/q is {1, …, ⌊L/q⌋}. Write B_q(L, τ; Q) = #{u ≤ ⌊L/q⌋ : τ − z_q < w_{Q_{<q}}(u) ≤ τ}; so N_L(τ; Q) = Σ_q B_q(L, τ; Q).

**Lemma 9.15 (the top level).** Δ_z(I) = Σ_{p ∈ P} ∫_{1−z_p}^{1} [ N_{I/p}(τ; P_{<p}) − N_{L_p}(τ + 1; P_{<p}) ] dτ, and Σ_{p ∈ P} ∫_{1−z_p}^{1} [ N_{L_p}(τ; P_{<p}) − N_{L_p}(τ + 1; P_{<p}) ] dτ = Σ_{k ≤ M} min((w(k) − 1)⁺, 1).

*Proof.* For real s ≥ 0 and 0 < z ≤ 1, (s + z − 1)⁺ − (s − 1)⁺ is the length of (s, s + z] ∩ (1, ∞), which is ∫_{1−z}^{1} [s > τ] dτ. Let b have the primes q₁ < … < q_m from P and partial sums s_i as above. Then (w(b) − 1)⁺ = Σ_i [(s_{i−1} + z_{q_i} − 1)⁺ − (s_{i−1} − 1)⁺] = Σ_i ∫_{1−z_{q_i}}^{1} [s_{i−1} > τ] dτ, and s_{i−1} = w_{P_{<q_i}}(b/q_i). Summing over b ∈ I gives Σ_p ∫_{1−z_p}^{1} N_{I/p}(τ; P_{<p}) dτ. The same computation with s − 1 in place of s gives Σ_{k ≤ M} (w(k) − 2)⁺ = Σ_p ∫_{1−z_p}^{1} N_{L_p}(τ + 1; P_{<p}) dτ. The second statement is the first identity for I = {1, …, M} together with (t − 1)⁺ − (t − 2)⁺ = min((t − 1)⁺, 1). ∎

**Definition (two-sided losses).** For an integer L ≥ 0, a real τ ≥ 0 and Q ⊆ P define λ⁻(L, τ; Q) and λ⁺(L, τ; Q) by recursion on L, with L′ = ⌊L/q⌋ and Q′ = Q_{<q}:

  λ⁻(L, τ; Q) = min( N_L(τ; Q),  Σ_{q ∈ Q, q ≤ L} min( B_q(L, τ; Q),  [τ ≥ z_q] λ⁻(L′, τ − z_q; Q′) + λ⁺(L′, τ; Q′) ) ),

  λ⁺(L, τ; Q) = min( L − N_L(τ; Q),  Σ_{q ∈ Q} min( L′ + 1 − B_q(L, τ; Q),  1 + [τ ≥ z_q] λ⁺(L′, τ − z_q; Q′) + λ⁻(L′, τ; Q′) ) ).

(L′ < L, so the recursion is well founded; both are 0 for L = 0; for q > L the term of q in λ⁺ is 1.)

**Proposition 9.16 (two-sided bound).** For every set J of L consecutive positive integers, every τ ≥ 0 and every Q ⊆ P,

  N_L(τ; Q) − λ⁻(L, τ; Q) ≤ N_J(τ; Q) ≤ N_L(τ; Q) + λ⁺(L, τ; Q).

*Proof.* By induction on L; for L = 0 there is nothing to prove. The first entries of the two outer minima are the trivial bounds 0 ≤ N_J ≤ L. For q ∈ Q the set J/q consists of L′ + ε_q consecutive positive integers with ε_q ∈ {0, 1}; let J″ be L′ consecutive ones among them (J″ = ∅ if L′ = 0). Write β_q(·) for the number of elements v of a set with τ − z_q < w_{Q′}(v) ≤ τ. Then β_q(J″) ≤ β_q(J/q) ≤ β_q(J″) + 1, and

  β_q(J″) = N_{J″}(τ − z_q; Q′) − N_{J″}(τ; Q′) if τ ≥ z_q,  β_q(J″) = L′ − N_{J″}(τ; Q′) if τ < z_q

(in the second case every element has w_{Q′} ≥ 0 > τ − z_q). The same formulas hold for {1, …, L′} and give B_q. By the induction hypothesis for the length L′ < L, applied to N_{J″}(τ − z_q; Q′) and to N_{J″}(τ; Q′),

  β_q(J/q) ≥ β_q(J″) ≥ B_q − [τ ≥ z_q] λ⁻(L′, τ − z_q; Q′) − λ⁺(L′, τ; Q′),  and β_q(J/q) ≥ 0;

  β_q(J/q) ≤ β_q(J″) + 1 ≤ B_q + 1 + [τ ≥ z_q] λ⁺(L′, τ − z_q; Q′) + λ⁻(L′, τ; Q′),  and β_q(J/q) ≤ L′ + 1.

Sum over q ∈ Q and use Lemma 9.14 for J and for {1, …, L}. (For q > L one has L′ = 0 and B_q = 0; such q contribute at least 0 and at most 1.) ∎

**Theorem F (a lower bound that does not involve the window).** For every window I of length M,

  Δ_z(I) ≥ GAIN(M; P, z) − LOSS(M; P, z),

where GAIN = Σ_{k ≤ M} min((w(k) − 1)⁺, 1) and LOSS = Σ_{p ∈ P} ∫_{1−z_p}^{1} λ⁻(L_p, τ; P_{<p}) dτ. Consequently Σ_{k ≤ M} (w(k) − 2)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺ holds in **every** window of length M as soon as LOSS(M; P, z) ≤ GAIN(M; P, z), which is a statement about the integers up to M only.

*Proof.* I/p contains L_p consecutive positive integers J″, so N_{I/p}(τ; P_{<p}) ≥ N_{J″}(τ; P_{<p}) ≥ N_{L_p}(τ; P_{<p}) − λ⁻(L_p, τ; P_{<p}) by Proposition 9.16. Insert this into the first identity of Lemma 9.15 and use the second. ∎

If all weights are multiples of 1/D, the functions of τ involved are constant on each interval [j/D, (j+1)/D), so GAIN and LOSS are finite sums and the criterion is a finite computation. For 0/1 weights (D = 1) the recursion is that of Theorem D with two additional trivial caps, and LOSS ≤ Λ(M; P).

**Conjecture 1.** LOSS(M; P, z) ≤ GAIN(M; P, z) for every M, every finite P and all weights z_p ∈ (0, 1].

By Theorem F this would prove (H_2) for all weights taken without multiplicity. For 0/1 weights it is Lemmas 9.12 and 9.13. I could not extend the injection of Lemma 9.13: for fractional weights a pair (q, p) has two kinds of descendants (the weight of q may or may not be enough to pass the level), the same product of primes is reached along several paths of the recursion, and the caps B_q have to be used in a regime where L_{qp} ≥ q.

**A cleaner statement that would also be enough.** Write P⁺(n) for the largest prime factor of n.

**Conjecture 2 (dominance).** Let Q be a finite set of primes with weights z_q > 0, τ ≥ 0, L ≥ 1, and J a set of L consecutive positive integers. Then

  #{v ∈ J : w_Q(v) > τ} ≥ #{u ≤ L : w_Q(u) > τ, and P⁺(u) ∉ Q or P⁺(u)² | u}.

**Conjecture 3 (matching).** Let Q be a finite set of primes, L ≥ 1, J a set of L consecutive positive integers, and X_Q(L) the set of k ≤ L such that P⁺(k) ∉ Q or P⁺(k)² | k (with 1 ∈ X_Q(L)). Then there is an injection φ : X_Q(L) → J such that every prime of Q dividing k divides φ(k).

**Proposition 9.17.** (a) Conjecture 3 for (Q, L, J) implies Conjecture 2 for (Q, L, J) and all weights and all τ. (b) If Conjecture 2 holds for all sets P_{<p} (p ∈ P) with the weights z, all τ and all lengths, then Δ_z(I) ≥ 0 for every window I of every length M; that is, (H_2) holds for the weight z taken without multiplicity.

*Proof.* (a) Every u counted on the right of Conjecture 2 lies in X_Q(L), and φ(u) ∈ J is divisible by every prime of Q dividing u, so w_Q(φ(u)) ≥ w_Q(u) > τ; φ is injective.

(b) Fix p ∈ P, write Q = P_{<p} and call u *top-simple* if P⁺(u) ∈ Q and P⁺(u)² ∤ u. As in the proof of Theorem F, N_{I/p}(τ; Q) ≥ #{u ≤ L_p : w_Q(u) > τ, u not top-simple}. Hence the integrand in Lemma 9.15 is at least

  #{u ≤ L_p : τ < w_Q(u) ≤ τ + 1} − #{u ≤ L_p : w_Q(u) > τ, u top-simple}.

Integrated and summed over p, the first term gives Σ_{k ≤ M} min((w(k) − 1)⁺, 1) by Lemma 9.15. In the second term, for a top-simple u ≤ L_p the number k = pu ≤ M has largest prime factor p, which divides it once, and the largest prime factor of k/p is in P and divides k once; so (p, u) is determined by k, and all primes of P dividing u are below p, whence w(k) = z_p + w_Q(u). The contribution of (p, u) is the length of {τ ∈ (1 − z_p, 1] : w_Q(u) > τ}, which is min(z_p, (w(k) − 1)⁺) ≤ min((w(k) − 1)⁺, 1). So Δ_z(I) ≥ Σ_{k ≤ M, k not of this form} min((w(k) − 1)⁺, 1) ≥ 0. ∎

Conjecture 3 contains no weights. It is not the matching of Section 6, which fails at M = 3241: there every composite k must go to a multiple of k/p for a prime p, here k need only go to an element carrying the primes of Q that divide k, and the numbers whose largest prime factor is a prime of Q dividing them once are not matched at all. For Q the set of all primes up to L/2, for which Section 6 fails, X_Q(L) consists of 1 and the numbers whose largest prime factor is repeated. For one level, τ < min z_q, Conjecture 2 says that a window covers at least as many integers as [1, L] does apart from those whose largest prime factor is a prime of Q dividing them once; this case is true, by Theorem D and the argument of Lemma 9.13 (the loss of coverage is at most Σ_q min(z₀(⌊L/q⌋; Q_{<q}), n_q + Λ(⌊L/q⌋; Q_{<q})), and the q-th term is at most the number of v ≤ L/q with all prime factors below q).

**Remarks.**

* *Why the induction of 9.7 does not carry over as it stands.* In Proposition 9.16 the loss λ⁻ at one level needs the gain λ⁺ at the next and conversely, and each branch has up to two descendants. For 0/1 weights there is one descendant and one level, the recursion is Λ, and the two potentials (numbers with a simple largest prime factor in Q; numbers whose two largest prime factors are distinct primes of Q) can overlap without harm. For fractional weights the two descendants of a branch need disjoint sets of integers to be charged to, and the simple potentials are too large for that.
* *Level by level it is false.* The stronger statement "#{b ∈ I : w(b) > τ} ≥ #{k ≤ M : w(k) > τ + 1} for every τ" would give (H_2) at once, but for 0/1 weights and small τ it is the statement of 9.4 that fails by Hensley–Richards. Conjecture 2 avoids this because the numbers with a simple largest prime factor in Q are left out on the right.
* *Multiplicity.* For fractional weights I do not know how to pass from w to Σ_p z_p v_p(n). The proof of Lemma 9.2 uses that a number b with a repeated prime of P has ω_P(b) ≥ 1, which is the threshold; with z_p < 1 a prime power p^i has w = z_p < 1 and the argument loses 1 − z_p for each such b. The recursion itself can probably be run with the prime powers of P as moduli, but I have not done it.
* *What this means for Erdős's question.* By linear programming duality (as in Section 3), (H_2) for all weights with multiplicity is the statement that for every set K of distinct integers up to M and every window I of length M there are numbers 0 ≤ y_b ≤ 1 (b ∈ I) with Σ_b y_b ≤ 2|K| and Σ_b y_b v_p(b) ≥ Σ_{k ∈ K} v_p(k) for every prime p: the fractional form of g(n) ≤ 2n. (Weights above 1 need not be considered: lowering z_p to 1 changes the right side of the dual by at least as much as the left, because the window contains at least as many factors p as {1, …, M}.) The 0/1 weights are the cuts of a flow problem, and Theorem E gives exactly its integral solution: all prime factors of all k ≤ M except two per k can be assigned to distinct prime factors of window elements, the same prime to the same prime, leaving at least one prime factor of every window element unused. That is weaker than the fractional cover, in which a window element serves all its primes at once.
