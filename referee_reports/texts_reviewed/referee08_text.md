# Text under review

You are asked to referee **Part C** (Theorem R′ and its corollary; Lemmas 9.1 to 9.5; Theorem A). Parts A and B are earlier material that Part C relies on.

## Setting and notation

A is a finite set of n integers ≥ 2 with largest element M. x ≥ 0 is an integer and I = {x+1, …, x+M} (M consecutive positive integers). g(A, x) is the least |B| over B ⊆ I with ∏A dividing ∏B. P⁺(a) is the largest prime factor of a, v_p the p-adic valuation, π the prime counting function, t⁺ = max(t, 0), and [·] is 1 if the statement inside holds and 0 otherwise. N_I(d) or N(d) is the number of multiples of d in I.

## Part A. The hinge inequality and Theorem R (Sections 1 to 3 of the source)

* **Hinge inequality (H_c).** For every completely additive w = Σ_p z_p v_p with 0 ≤ z_p ≤ 1, every m ≥ 1 and every window I of m consecutive positive integers,
  Σ_{k ≤ m} (w(k) − c)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺.

**Theorem R.** Let c ≥ 2 be real and assume (H_c). Let n ≥ 1 and let Y ≥ 3 be an integer with Y − π(Y − 1) ≥ cn. Then

  g(n) < cn + π(Y − 1).

Since the least such Y is (1 + o(1))cn, this gives **g(n) ≤ cn + O(n / log n)**.

## 3. Proof of Theorem R

Fix A with |A| = n, M = max A, x ≥ 0, I = {x+1, …, x+M}, and an integer Y ≥ 3 with Y − π(Y − 1) ≥ cn. Write P⁺(a) for the largest prime factor of a, and N_I(d) for the number of multiples of d in I. Two standard facts: N_I(d) ≥ ⌊M/d⌋ for every d ≥ 1, and ∏_{b ∈ I} b is divisible by M!.

Split A = S ∪ T with

  T = {a ∈ A : P⁺(a) ≥ Y},  S = A ∖ T,  s = |S|, t = |T|.

**Step 1: the smooth part S, by linear programming.** If S is empty put B_S = ∅. Otherwise let 𝒫 be the set of primes dividing ∏S (all are < Y), R_p = Σ_{a ∈ S} v_p(a), and

  τ* = min { Σ_{b ∈ I} y_b : Σ_{b ∈ I} v_p(b) y_b ≥ R_p for p ∈ 𝒫, 0 ≤ y_b ≤ 1 }.

This is feasible (y ≡ 1), because ∏S | M! | ∏I.

*Duality.* By LP duality (the primal is feasible and bounded), τ* = max over z ≥ 0 of Σ_{a ∈ S} w_z(a) − Σ_{b ∈ I} (w_z(b) − 1)⁺, where w_z = Σ_{p ∈ 𝒫} z_p v_p, and the maximum is attained. It is attained with all z_p ≤ 1: with the other coordinates fixed, the objective is affine in z_p on [1, ∞), because every multiple b of p then has w_z(b) ≥ 1, and its slope is R_p − Σ_{b ∈ I} v_p(b) ≤ 0. So any coordinate above 1 can be lowered to 1 without loss, one at a time. The inequality R_p ≤ Σ_{b ∈ I} v_p(b) is just ∏S | ∏I; it does not need the window length to equal max S. (This is the duality lemma in the "conditional linear bound" section of Chen's paper.)

*Value.* For that z, since S ⊆ [1, M] and I has length M, (H_c) with m = M gives
  Σ_{a ∈ S} w_z(a) ≤ cs + Σ_{k ≤ M} (w_z(k) − c)⁺ ≤ cs + Σ_{b ∈ I} (w_z(b) − 1)⁺,
so τ* ≤ cs.

*Rounding.* Let y* be an optimal vertex and B_S = {b : y*_b > 0}. Then ∏S | ∏B_S. A vertex is fixed by M independent tight constraints, of which at most |𝒫| are covering constraints, so at most |𝒫| coordinates are fractional, and |B_S| − τ* = Σ_{fractional b} (1 − y*_b) < |𝒫| when there is a fractional coordinate, and is 0 otherwise. Since 𝒫 is nonempty and |𝒫| ≤ π(Y − 1), for S ≠ ∅ we get

  |B_S| < cs + π(Y − 1).  (1)

**Step 2: the part T, two elements each.** For a ∈ T put p_a = P⁺(a) ≥ Y and m_a = a / p_a.

*β.* For a prime p ≥ Y let T_p = {a ∈ T : p_a = p}. These are distinct multiples of p in [1, M], so |T_p| ≤ ⌊M/p⌋ ≤ N_I(p). Choose an injection β_p from T_p into the multiples of p in I, and set β(a) = β_{p_a}(a). (β(a) = β(a′) is allowed when p_a ≠ p_{a′}, and β(a) may lie in B_S.)

*γ.* Go through T in any order. For a with m_a > 1 choose γ(a), a multiple of m_a in I that lies outside B_S, outside β(T), and differs from every γ chosen earlier. The excluded set has at most |B_S| + t + (t − 1) elements, while N_I(m_a) ≥ ⌊M/m_a⌋ ≥ a/m_a = p_a ≥ Y (a/m_a is an integer and M ≥ a). If S ≠ ∅, then by (1) and c ≥ 2, |B_S| + 2t < cs + π(Y − 1) + 2t ≤ cn + π(Y − 1) ≤ Y. If S = ∅, then |B_S| + 2t = 2n ≤ cn ≤ Y. Either way |B_S| + 2t − 1 < Y, so a valid choice exists.

**Step 3: B = B_S ∪ β(T) ∪ γ(T) works.** Let Γ be the set of chosen γ's; it is disjoint from B_S ∪ β(T) and the γ(a) are distinct. Fix a prime q.

* If q < Y: no p_a equals q, so the demand is Σ_{a ∈ S} v_q(a) + Σ_{a ∈ T} v_q(m_a). B_S supplies at least the first sum and the disjoint set Γ supplies at least the second, because m_a | γ(a).
* If q ≥ Y: elements of S contribute nothing, and the demand is Σ_{a ∈ T} v_q(m_a) + |T_q|. Γ supplies the first sum. The |T_q| elements β(a), a ∈ T_q, are distinct, divisible by q, and not in Γ, so they supply the second.

Hence ∏A | ∏B and |B| ≤ |B_S| + 2t. If S ≠ ∅, (1) gives

  |B| < cs + π(Y − 1) + 2t ≤ cn + π(Y − 1).

If S = ∅, then |B| ≤ 2n ≤ cn < cn + π(Y − 1), since π(Y − 1) ≥ 1 for Y ≥ 3. ∎

**Why this avoids the linear integrality gap.** The gap instances in Chen's paper (n large primes, each with one highly divisible multiple) consist entirely of elements with a large prime factor. Here such elements never enter the LP. They cost two interval elements each by a direct argument, and only primes below Y ≈ cn, of which there are O(n / log n), are ever rounded.

**Explicit corollaries.** By Rosser–Schoenfeld, π(u) < 1.25506 u / ln u for u > 1. The function u(1 − 1.25506 / ln u) is increasing for u ≥ 10⁵, and π(Y − 1) ≤ π(Y).
For c = 97/10 and n ≥ 10⁵ take Y = ⌈10.8n⌉ ≥ 1.08·10⁶: Y − π(Y − 1) ≥ Y − π(Y) > 10.8n (1 − 1.25506 / ln(1.08·10⁶)) > 9.82n ≥ cn, and the bound is < 9.7n + 1.25506 · (10.8n + 1) / 13.89 < 10.7n. For 40 ≤ n ≤ 10⁵ the inequality bound < 12n is checked directly by `bound_table.py`.
For c = 56501/6400 and n ≥ 10⁵ take Y = ⌈9.9n⌉: in the same way Y − π(Y − 1) > 8.99n ≥ cn and the bound is < 9.75n. For 35 ≤ n ≤ 10⁵ the inequality bound < 11n is checked by the same script.

## Part B. Lemma M (Section 6 of the source)

**Definition.** For k ≥ 2 and a window element b, write k ~ b if k / gcd(k, b) is 1 or a prime. Equivalently, b is a multiple of k/p for some prime p | k: the element b contains all of k except at most one prime factor. Let Γ(A, I) be the bipartite graph of this relation between A and I.

**Lemma M (matching gives 2n).** If μ : A → I is injective with a ~ μ(a) for every a ∈ A, then there is B ⊆ I with |B| ≤ 2|A| and ∏A | ∏B. More generally, if μ is only defined on A′ ⊆ A, then g(A, x) ≤ 2|A′| + Σ_{a ∉ A′} Ω(a) ≤ 2n + (n − |A′|) log₂ M.

Here I has length M = max A; any length at least max A works.

*Proof.* Put g_a = gcd(a, μ(a)). For a prime p the window has Σ_{b ∈ I} v_p(b) ≥ v_p(M!) ≥ Σ_{a ∈ A} v_p(a) units of p: the first inequality because (x+1)⋯(x+M)/M! is a binomial coefficient, the second because A consists of distinct integers in [2, M], so ∏A | M!. The parts g_a use v_p(g_a) ≤ v_p(μ(a)) units at the distinct elements μ(a). What is still owed at p is r_p = Σ_a (v_p(a) − v_p(g_a)), which is the number of a whose missing prime is p. What is still free at p is Σ_b v_p(b) − Σ_a v_p(g_a) ≥ r_p. So the r_p missing units can be placed on free units, one unit each. Let B be μ(A) together with every element that receives a unit. Then B supplies every prime in full, and |B| ≤ |A| + Σ_p r_p ≤ 2|A|. For unmatched elements place all Ω(a) units the same way. ∎

## Part C. The claims under review (Section 9 of the source)



### 9.1 Only the smooth elements cost more than two

Theorem R charges c window elements to every element of A without a prime factor ≥ Y, with Y ≈ cn. The threshold can be much lower, and the price c is only paid for the elements below it.

**Theorem R′.** Let c ≥ 2 be real and assume (H_c). Let A be a set of n integers ≥ 2 with largest element M, let x ≥ 0, and let Y ≥ 3 be an integer. Put S = {a ∈ A : P⁺(a) < Y}, s = |S|, T = A ∖ S, and for a prime p let T_{≤p} = {a ∈ T : P⁺(a) ≤ p}. Suppose that for every a ∈ T, with p = P⁺(a),

  p ≥ cs + π(Y − 1) + |T_{≤p}|.  (2)

Then g(A, x) < 2n + (c − 2)s + π(Y − 1) if S ≠ ∅, and g(A, x) ≤ 2n if S = ∅.

*Proof.* Step 1 of Section 3 is unchanged: it gives B_S ⊆ I with ∏S | ∏B_S and |B_S| < cs + π(Y − 1) when S ≠ ∅, and B_S = ∅ when S = ∅.

*Step 2′ (the parts a / P⁺(a)).* List T as a₁, …, a_t with P⁺(a₁) ≤ P⁺(a₂) ≤ … ≤ P⁺(a_t), and write p_i = P⁺(a_i), m_i = a_i / p_i. For i = 1, …, t in turn, if m_i > 1 choose γ(a_i), a multiple of m_i in I that is not in B_S and differs from every γ chosen before. There are at least ⌊M/m_i⌋ ≥ p_i multiples of m_i in I. The excluded elements number at most |B_S| + (i − 1) ≤ |B_S| + |T_{≤p_i}| − 1, because a₁, …, a_i all lie in T_{≤p_i}. By (2) and the bound on |B_S| this is less than p_i, so a choice exists. Let Γ be the set of chosen γ's. It is disjoint from B_S and has at most t elements.

*Step 3′ (the single primes).* Let q ≥ Y be a prime and T_q = {a ∈ T : P⁺(a) = q}. As in the proof of Lemma M, Σ_{b ∈ I} v_q(b) ≥ v_q(M!) ≥ Σ_{a ∈ A} v_q(a) = Σ_{a ∈ T} v_q(m_a) + |T_q|, where m_a = a / P⁺(a); elements of S are not divisible by q. Call the pairs (b, i) with b ∈ I and 1 ≤ i ≤ v_q(b) the *units* of q. Reserve v_q(m_a) units at γ(a) for each a ∈ T with m_a > 1; this is possible because m_a | γ(a) and the γ(a) are distinct. At least |T_q| units are not reserved. Choose |T_q| of them and let U_q be the set of elements b that occur; |U_q| ≤ |T_q|.

Put B = B_S ∪ Γ ∪ ⋃_{q ≥ Y} U_q. For a prime q′ < Y the demand is Σ_{a ∈ S} v_{q′}(a) + Σ_{a ∈ T} v_{q′}(m_a); B_S supplies the first sum and the disjoint set Γ the second. For a prime q ≥ Y the demand is Σ_{a ∈ T} v_q(m_a) + |T_q|, and B contains that many distinct units of q (the reserved ones and the chosen ones). So ∏A | ∏B, and |B| ≤ |B_S| + t + Σ_q |T_q| = |B_S| + 2t. If S ≠ ∅ this is less than cs + π(Y − 1) + 2(n − s). ∎

Compared with Section 3, the multiples of the large primes are no longer fixed in advance (they are placed at the end by counting, as in Lemma M), so an element only has to avoid the elements chosen for numbers with a smaller largest prime factor.

**Consequences.**

* *Theorem R, slightly sharpened.* If Y − π(Y − 1) ≥ cn then (2) holds, since cs + π(Y − 1) + |T_{≤p}| ≤ cs + (n − s) + π(Y − 1) ≤ cn + π(Y − 1) ≤ Y ≤ p. So in Theorem R the bound cn + π(Y − 1) can be replaced by 2n + (c − 2)s + π(Y − 1), where s is the number of elements of A with all prime factors below Y.
* **Corollary R′.** Assume (H_c). Let 0 ≤ θ ≤ 1, let Y be the least integer ≥ 3 with Y − π(Y − 1) ≥ (1 + (c − 1)θ)n, and suppose at most θn elements of A have all their prime factors below Y. Then g(A, x) < (2 + (c − 2)θ)n + π(Y − 1). (Condition (2): cs + π(Y − 1) + |T_{≤p}| ≤ n + (c − 1)s + π(Y − 1) ≤ Y ≤ p.)
* With the Lean-checked threshold c = 97/10 this is unconditional: **if at most θn elements of A have all prime factors below about (1 + 8.7θ)n, then g(A, x) ≤ (2 + 7.7θ)n + O(n / log n).** In particular g(A, x) ≤ (2 + o(1))n for every family of sets in which only o(n) elements have all prime factors ≤ (1 + o(1))n.

So Erdős's question is now a question about sets in which a positive proportion of the elements have no prime factor larger than about n. Elements with a larger prime factor cost two window elements each, whatever the rest of the set looks like. (For the exact bound 2n, Corollary G gives the same kind of statement without any hinge inequality, under a stronger hypothesis.)

### 9.2 The hinge inequality with 0/1 weights is a sieve inequality

Let P be a set of primes and let ω_P(m), Ω_P(m) be the number of prime factors of m in P without and with multiplicity. The hinge inequality (H_2) for the weight z_p = 1 on P and 0 elsewhere is

  (H_2[P])  Σ_{k ≤ M} (Ω_P(k) − 2)⁺ ≤ Σ_{b ∈ I} (Ω_P(b) − 1)⁺  for every M and every window I of M consecutive positive integers.

Chen's repository lists threshold 4 for 0/1 weights; I did not find threshold 2 there for any class of sets beyond a single prime, but I only read its README.

Fix M and I. Write N(d) for the number of multiples of d in I and ε_d = N(d) − ⌊M/d⌋ ∈ {0, 1}. Let S(I) be the number of b ∈ I with no prime factor in P, and S₀, S₁, S₂ the number of k ≤ M with Ω_P(k) = 0, = 1, ≥ 2. Put E = Σ_{p ∈ P} Σ_{j ≥ 1} ε_{p^j} (a finite sum) and E₁ = Σ_{p ∈ P} ε_p.

**Lemma 9.1 (identity).** Σ_{b ∈ I} (Ω_P(b) − 1)⁺ − Σ_{k ≤ M} (Ω_P(k) − 2)⁺ = E + S(I) − S₀ + S₂.

*Proof.* Σ_{b ∈ I} Ω_P(b) = Σ_{p, j} N(p^j) and Σ_{k ≤ M} Ω_P(k) = Σ_{p, j} ⌊M/p^j⌋, so the two differ by E. For an integer t ≥ 0, (t − 1)⁺ = t − [t ≥ 1] and (t − 2)⁺ = t − 2[t ≥ 2] − [t = 1]. Hence the left side equals E − (M − S(I)) + 2S₂ + S₁, and M = S₀ + S₁ + S₂. ∎

So (H_2[P]) for the window I says exactly

  S(I) ≥ S₀ − S₂ − E:

*a window contains at least as many integers free of P as the initial segment does, minus the number of k ≤ M with two or more prime factors in P, minus the number of prime powers of P that have an extra multiple in the window.* It is a lower-bound sieve statement for an arbitrary set of primes in an arbitrary interval.

**Corollary 9.1 (thick sets).** If S₂ ≥ S₀, then (H_2[P]) holds for every window of length M. (This is the 0/1 case of the "affine certificate" remark in Chen's repository.) For P the set of all primes up to some bound y ≥ 5 and M large this is the case, which is why the weight Ω itself is harmless.

**Lemma 9.2.** Σ_{b ∈ I} (Ω_P(b) − 1)⁺ − Σ_{k ≤ M} (Ω_P(k) − 2)⁺ ≥ Σ_{b ∈ I} (ω_P(b) − 1)⁺ − Σ_{k ≤ M} (ω_P(k) − 2)⁺.

*Proof.* Σ_{b ∈ I} ω_P(b) = Σ_p N(p), so S(I) = M − Σ_p N(p) + Σ_{b ∈ I} (ω_P(b) − 1)⁺ = M − Σ_{k ≤ M} ω_P(k) − E₁ + Σ_{b ∈ I} (ω_P(b) − 1)⁺. Insert this into Lemma 9.1 and use M − S₀ + S₂ = S₁ + 2S₂ = Σ_{k ≤ M} min(Ω_P(k), 2): the left side equals (E − E₁) + Σ_{b ∈ I} (ω_P(b) − 1)⁺ − Σ_{k ≤ M} [ω_P(k) − min(Ω_P(k), 2)]. Now E ≥ E₁, and ω_P(k) − min(Ω_P(k), 2) ≤ (ω_P(k) − 2)⁺ (if ω_P(k) ≥ 2 both sides are ω_P(k) − 2; otherwise the left side is ≤ 0). ∎

**Lemma 9.3 (pairs).** For q < p in P let
σ(q, p) = #{b ∈ I : q is the smallest prime of P dividing b, and p | b},
τ(q, p) = #{k ≤ M : q is the smallest prime of P dividing k, p | k, and some r ∈ P with q < r < p divides k}.
Then Σ_{b ∈ I} (ω_P(b) − 1)⁺ = Σ_{q < p} σ(q, p) and Σ_{k ≤ M} (ω_P(k) − 2)⁺ = Σ_{q < p} τ(q, p).

*Proof.* If the primes of P dividing b are q₁ < q₂ < … < q_t with t ≥ 1, then b is counted in σ(q₁, q_l) for l = 2, …, t and in no other σ: t − 1 times. A number k with such primes is counted in τ(q₁, q_l) exactly for l = 3, …, t: t − 2 times if t ≥ 2, and not at all otherwise. ∎

**Lemma 9.4 (two bounds).** Let q < p in P and L = ⌊M/(qp)⌋. Then
(i) σ(q, p) ≥ L − Σ_{r ∈ P, r < q} (⌊L/r⌋ + 1), and
(ii) τ(q, p) ≤ Σ_{r ∈ P, q < r < p} ⌊L/r⌋.

*Proof.* (i) The multiples of qp in I are the numbers qp·j with j in a set of N(qp) ≥ L consecutive integers; fix L consecutive ones. For such j, the number b = qp·j has q as its smallest prime from P unless some r ∈ P with r < q divides j, and L consecutive integers contain at most ⌊L/r⌋ + 1 multiples of r. (ii) A number k counted by τ(q, p) is qp·u with u ≤ L, and the prime r divides u. ∎

**Theorem A (thin sets).** If Σ_{p ∈ P} 1/p ≤ 1/2, then σ(q, p) ≥ τ(q, p) for all q < p in P, and therefore (H_2[P]) holds for every M and every window of M consecutive positive integers.

*Proof.* Let q < p in P and L = ⌊M/(qp)⌋. If no r ∈ P with q < r < p satisfies r ≤ L, then τ(q, p) = 0 by (ii). Otherwise there is such an r, so L ≥ r ≥ q + 1. The number of primes below q is 0 for q = 2 and at most (q − 1)/2 for odd q (the prime 2 and the odd numbers from 3 to q − 2), hence at most (L − 2)/2. By Lemma 9.4,

  σ(q, p) − τ(q, p) ≥ L − (L − 2)/2 − Σ_{r ∈ P, r < p, r ≠ q} ⌊L/r⌋ ≥ L/2 + 1 − L Σ_{r ∈ P} 1/r ≥ 1.

Lemmas 9.2 and 9.3 give (H_2[P]). ∎

The proof only uses Σ 1/r ≤ 1/2 over the r ∈ P below p other than q, for pairs q < p that have a third prime of P between them.

**Lemma 9.5 (one anchor).** For every a ∈ P,
Σ_{b ∈ I} (Ω_P(b) − 1)⁺ − Σ_{k ≤ M} (Ω_P(k) − 2)⁺ ≥ #{k ≤ M : a | k, ω_P(k) ≥ 2} − Σ_{k ≤ M, a ∤ k} (ω_P(k) − 2)⁺.

*Proof.* Σ_{b ∈ I} (ω_P(b) − 1)⁺ ≥ Σ_{b ∈ I, a | b} (ω_P(b) − 1) = Σ_{p ∈ P, p ≠ a} N(ap) ≥ Σ_{p ≠ a} ⌊M/(ap)⌋ = Σ_{k ≤ M, a | k} (ω_P(k) − 1). Subtract Σ_{k ≤ M} (ω_P(k) − 2)⁺ and use Lemma 9.2; for a | k, (ω_P(k) − 1) − (ω_P(k) − 2)⁺ = [ω_P(k) ≥ 2]. ∎

Only the lower bounds N(d) ≥ ⌊M/d⌋ are used here. More generally any forest on the vertex set P gives a bound of this kind, and the star at the smallest prime is the best forest.

### 9.3 What these results do not reach

* **The gap for 0/1 weights.** Theorem A covers Σ 1/p ≤ 1/2. Corollary 9.1 covers sets with S₂ ≥ S₀; for a set of primes spread over a long range this happens roughly when Σ 1/p ≥ 1.15 (if the number of prime factors from P behaved like a Poisson variable with mean λ, the condition would be e^(−λ)(2 + λ) ≤ 1). In between, and for sets that are thick only on part of their range, neither argument applies.
* **Why a pair-by-pair proof cannot work in general.** σ(q, p) counts the integers free of the primes of P below q in a window of length about M/(qp), and τ(q, p) counts such integers in the initial segment of the same length that have one further prime factor in P between q and p. When P contains all primes below q, a short window can contain far fewer such integers than the initial segment (the counting fact C′ of Section 7.5 is the first instance, and in general this is the phenomenon behind Jacobsthal's function and Maier's theorem). Then σ < τ for some pairs, although the total still works out because the same window elements carry additional small prime factors and are counted in other pairs. This is the same obstacle as in Section 7, in a cleaner form.
* **General weights.** Nothing in this section applies to weights strictly between 0 and 1. I do not know a reduction of (H_2) to its 0/1 case: averaging over random 0/1 weights goes the wrong way on the right-hand side.
* **What would be needed.** For 0/1 weights: one argument that combines the forced coincidences among multiples of small products (Theorem A) with the surplus that thick sets have (Corollary 9.1), with no loss in the constant. For Erdős's question, by Theorem R′ and Section 3: the fractional cover bound (2 + o(1))s for sets of s integers all of whose prime factors are at most about s.
