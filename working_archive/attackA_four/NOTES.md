# Attack A on the four-factor case: (H4), statement (M₂), and an induction on p

*12 November 2026. Working notes; nothing here is refereed. Section 2 has complete proofs. Section 3 lists what is refuted. Section 4 lists what is only tested. Section 5 says where the proof stops.*

> **Summary.** **(H4) is neither proved nor refuted.**
>
> * **The cleaner target (M₂) is not refuted, and it cannot be refuted without refuting Statement (M).** (M₂) for arbitrary graphs follows from Statement (M). It is equivalent to a matching statement. For L < 8p it *is* Statement (M). No failure was found, for arbitrary graphs or for threshold graphs:
>   * exhaustively, for every graph with p ≤ 11, at every window position, for L up to 3000;
>   * adversarially, for p ≤ 79.
>
>   The threshold structure is not needed for the truth of (M₂). It is also not used by the reduction below.
> * **Proved (Proposition B).** This is an induction on p, adapted from Proposition 9.19 of the note. If one licence statement (EX₁\*\*) holds for every prime p′ ≤ p, then (M₂) holds for p, and hence (H4) holds for p. (EX₁\*\*) is about sources with **at most one** prime factor below p. It held in all 11,500 windows tested (p ≤ 150). Each window was decided by an exact flow computation or certified by an explicit flow. The induction step itself was checked by building φ explicitly on actual integers.
> * **Two stronger forms of the licence statement are false (by computation).** These are the forms with p-smooth licences.
> * **Also proved:**
>   * Proposition F needs (H4) only for sources with Ω(u) ≤ 3.
>   * An additive error of O(1) per prime in (H4) still gives g(A, x) ≤ 2n + O(n / log n).
>   * Any decomposition into sieve pieces sieves the source pieces of the complete graph by at least 2/3 of the primes on average (Lemma O). This is the precise form of why piece-by-piece arguments must transfer surplus between pieces.
> * **Where it stops.** (EX₁\*\*) is not proved. I expect it to fail for astronomically large p (Section 5.2). So Proposition B alone cannot give (H4) for all p.

Notation as in `four/NOTES.md` and Section 9.10 of the note.

* P_{<p} is the set of primes below p, and m = π(p − 1).
* m_p(n) is the p-smooth part of n (the part made of primes below p).
* Ω_{<p} counts prime factors below p, with multiplicity.
* P⁺(n) is the largest prime factor of n.
* Φ_p(y) is the number of p-rough integers ≤ y (1 counted).
* q always denotes the largest prime below p.
* For k ≥ 0, S^p_k(L) = {u ≤ L : P⁺(u) ≥ p, Ω_{<p}(u) ≤ k}.

## 1. Statements

**(H4)** *(from `four/NOTES.md`)* For every prime p, all z_r ∈ [0, 1] (r < p), every θ ∈ [0, 1), every L ≥ 1 and every window J of L consecutive positive integers:

 #{c ∈ J : w_{<p}(c) > θ} ≥ #{u ∈ S^p_2(L) : w_{<p}(u) > θ}.

**(H4′)** The same inequality, with the sources restricted to S′_p(L) = {u ≤ L : P⁺(u) ≥ p, 1 ≤ Ω_{<p}(u) ≤ 2, Ω(u) ≤ 3}.

**(M₂), inequality form, for (p, L, J).** Let H ⊆ P_{<p} be a set of primes and G a graph on P_{<p} (a loop at r stands for r²). Let 𝒰 = 𝒰(H, G) be the set of integers divisible by a prime of H, or by r·r′ for an edge {r, r′} of G. Then for every such H and G:

 #(J ∩ 𝒰) ≥ #(S^p_2(L) ∩ 𝒰).

**(M₂), matching form, for (p, L, J).** There is an injection φ : S^p_2(L) → J with m_p(u) | φ(u) for every u.

More generally, **(M_k)(p, L, J)** is the same with S^p_k(L). (M_∞) is Statement (M) of Section 9.9 of the note. (M₁) is the matching form of Lemma H.

**(EX_{k−1}\*\*)(p, ℓ, K)** *(new)*. Let q < p be consecutive primes, ℓ ≥ 1, and K a window of ℓ consecutive positive integers. The statement asks for two injections:

* an injection φ₁ : S^p_{k−1}(ℓ) → K with m_p(u) | φ₁(u);
* an injection ψ : N → W_k with m_q(φ₁(u)) | ψ(u) for u ∈ N.

Here

 N = {u : m_q(φ₁(u)) ≠ m_q(u)}  (the *displaced* sources),
 W_k = {w ≤ ℓ : Ω_{<q}(w) ≤ k} ∖ (S^p_{k−1}(ℓ) ∖ N)  (the possible *licences*).

A source is displaced when its host has a different part below q. Licences may be p-smooth, and they may also be non-smooth with Ω_{<p} ≥ k. They need not occur in K.

Two stronger variants were also tested (Section 3):

* **(EX₁\*)**: licences must be p-smooth, with Ω_{<q} ≤ 2 and m_p(φ₁(u)) | ψ(u); displaced is defined by m_p.
* **(EX₁\*=)**: in addition the licence is the host's p-smooth part itself.

Both imply (EX₁\*\*): take ψ = the same licence. It is p-smooth, so it is not in S^p_1, and m_q(host) | m_p(host) | ψ.

## 2. Proved results (complete proofs, not refereed)

**Proposition A1 (Hall).** For fixed (p, L, J), the matching form of (M₂) is equivalent to the inequality form for all H and G. Both are equivalent to the following: #(J ∩ 𝒰) ≥ #(S^p_2(L) ∩ 𝒰) for every set 𝒰 of positive integers that is closed under taking multiples and whose membership depends only on the p-smooth part.

*Proof.*

* *Matching ⇒ every 𝒰.* If u ∈ S ∩ 𝒰, then m_p(u) ∈ 𝒰 (membership depends only on the p-smooth part). Since m_p(u) | φ(u), φ(u) is a multiple of m_p(u), so φ(u) ∈ 𝒰. And φ is injective.
* *Every 𝒰 ⇒ the (H, G) forms.* These are special cases.
* *(H, G) forms ⇒ matching.* Use Hall's theorem on the bipartite graph u ~ c ⟺ m_p(u) | c. Take X ⊆ S^p_2(L) and M_X = {m_p(u) : u ∈ X}; each element of M_X has Ω ≤ 2.
  * If 1 ∈ M_X, then N(X) = J and |J| = L > |S^p_2(L)| ≥ |X|, since S^p_2(L) ⊆ [2, L].
  * Otherwise let H be the primes in M_X and G the pairs {r, r′} with rr′ ∈ M_X. Then N(X) = J ∩ 𝒰(H, G) and X ⊆ S^p_2(L) ∩ 𝒰(H, G). So |N(X)| ≥ |X|. ∎

**Proposition A2.**

* (a) (M) at (p, L, J) implies (M₂) at (p, L, J).
* (b) (M₂) at (p, L, J), in matching form, implies (H4) at (p, L, J) for all weights z and all θ. No threshold structure is used.
* (c) If L < 8p, then (M₂) at (p, L, J) *is* (M) at (p, L, J).
* (d) Consequently (M₂) and (H4) hold for every p ≤ 17, provided Theorems H and H′ of the note hold (those theorems are not refereed).

*Proof.*

* (a) Restrict the injection of (M) to S^p_2(L).
* (b) Every source of (H4) lies in S^p_2(L). Since m_p(u) | φ(u) and z ≥ 0, we have w_{<p}(φ(u)) ≥ w_{<p}(u) > θ. And φ is injective.
* (c) If u ≤ L and P⁺(u) ≥ p, then m_p(u) ≤ L/p < 8, so Ω(m_p(u)) ≤ 2. Hence S^p_2(L) is the whole source set of (M).
* (d) Theorems H and H′ prove (M) for p ≤ 17; apply (a) and (b). ∎

So (M₂) for arbitrary graphs sits strictly between (H4) and (M). A counterexample to (M₂) would be a counterexample to (M). In the range L < 8p, proving (M₂) means proving (M).

**Proposition A3 (Proposition F needs only (H4′)).**

*Proof.* Look at the proof of Proposition F (`four/NOTES.md`, or Section 3 of `referee15/paper_under_review.md`). Take a ∈ S with Ω(a) ∈ {3, 4} and prime factors r₁ ≤ … ≤ r_Ω.

* The pair (p, 1) receives the source u = a/p exactly when p = r_i is the first copy of p, for some i ∈ {2, …, Ω − 1}.
* Then Ω(u) = Ω(a) − 1 ≤ 3 and Ω_{<p}(u) = i − 1 ∈ {1, 2}.
* Also P⁺(u) ≥ p, because r_{i+1}, …, r_Ω ≥ p all divide u, and there is at least one of them.
* So every source at a pair (p, 1) lies in S′_p(⌊M/p⌋). The case j = 1 of that proof uses (H4) only for these sources.
* The pairs (p, 2) and (p, 3) use Lemma H and trivial counts, as before. ∎

**Proposition A4 (an additive error in (H4) is affordable).** For each prime p < Y, let e_p ≥ 0 be a number such that

 #{c ∈ J : w_{<p}(c) > θ} ≥ #{u ∈ S′_p(L) : w_{<p}(u) > θ} − e_p

for all z, θ, L, J. Put E = Σ_{p<Y} e_p. Suppose every a ∈ A with P⁺(a) < Y has Ω(a) ≤ 4, and Y − π(Y − 1) ≥ 2n + E. Then g(A, x) < 2n + E + π(Y − 1) for every x. In particular:

* if e_p ≤ C for all p, then g(A, x) ≤ 2n + O(n / log n) for this class of sets;
* if e_p = o(log p) uniformly, then g(A, x) ≤ (2 + o(1))n.

*Proof.*

1. In the proof of Proposition F, integrate the inequality with the error over θ ∈ [1 − z_p, 1). This interval has length z_p ≤ 1. It gives Σ_{c∈J} ℓ(w_{<p}(c), z_p) ≥ Σ_u ℓ(w_{<p}(u), z_p) − e_p z_p. Nothing else changes.
2. Summing over the pairs gives (∗) up to an additive error E′ ≤ E. Only primes p < Y occur, because the weight lives on primes that divide ∏S.
3. In the proof of Theorem R (Section 3 of the note), the step "Value" now gives τ\* ≤ 2s + E.
4. The rounding step gives |B_S| < 2s + E + π(Y − 1). (If no coordinate is fractional, then |B_S| = τ\*, and π(Y − 1) ≥ 1.)
5. Step 2 needs |B_S| + 2t − 1 < Y. This holds, because |B_S| + 2t < 2n + E + π(Y − 1) ≤ Y.
6. Hence |B| < 2n + E + π(Y − 1). If S = ∅, then |B| ≤ 2n as before.
7. For the "in particular": with e_p ≤ C, E ≤ Cπ(Y). The least Y with Y − (C + 1)π(Y − 1) ≥ 2n is Y = 2n(1 + O(1/log n)). ∎

So for the application it is enough to prove (H4′) up to a bounded additive loss for each prime. That target has not been tested separately. The certificates of `four/` fall short by amounts that grow with p (Section 3), so they do not give it.

**Proposition B_k (induction on p).** Let k ≥ 1, let q < p be consecutive primes, let L ≥ 1, and let J be a window of length L. Put L₁ = ⌊L/q⌋. Suppose:

* (i) (M_k)(q, L, J) holds, i.e. there is an injection φ₀ : S^q_k(L) → J with m_q(v) | φ₀(v);
* (ii) if L₁ ≥ 1, then (EX_{k−1}\*\*)(p, L₁, J₁) holds for some set J₁ of L₁ consecutive elements of J/q, with data φ₁, N, ψ.

Then (M_k)(p, L, J) holds.

*Proof.* This is the proof of Proposition 9.19 of the note, with the domains tracked.

1. *Sources divisible by q.* If u ∈ S^p_k(L) and q | u, then u = q u₁ with u₁ ≤ L₁ and P⁺(u₁) ≥ p (the prime ≥ p divides u₁). Also Ω_{<p}(u₁) ≤ k − 1. So u₁ ∈ S^p_{k−1}(L₁), and conversely. Put φ(q u₁) = q φ₁(u₁) ∈ J. Then m_p(q u₁) = q m_p(u₁) divides it. Let O be the set of these values.
2. *The map θ.* Define θ : O → [1, L] by θ(q φ₁(u₁)) = q u₁ if u₁ ∉ N, and q ψ(u₁) if u₁ ∈ N.
   * *θ is injective.* Inside each kind, because φ₁ and ψ are injective. Across the kinds, q u₁ = q ψ(u₁′) would put u₁ ∈ S^p_{k−1}(L₁) ∖ N inside W_k, which is excluded.
   * *Its values lie in S^q_k(L).* They are multiples of q, so P⁺ ≥ q. They are at most q L₁ ≤ L. And Ω_{<q}(q u₁) = Ω_{<q}(u₁) ≤ k − 1, while Ω_{<q}(q w) = Ω_{<q}(w) ≤ k.
   * *For h ∈ O, m_q(h) | m_q(θ(h)).* If u₁ ∉ N, then m_q(h) = m_q(φ₁(u₁)) = m_q(u₁) = m_q(q u₁). If u₁ ∈ N, then m_q(h) = m_q(φ₁(u₁)) divides ψ(u₁). It is q-smooth, so it divides m_q(ψ(u₁)) = m_q(q ψ(u₁)).
3. *Sources not divisible by q.* Let u ∈ S^p_k(L) with q ∤ u. Then u ∈ S^q_k(L), because Ω_{<q}(u) = Ω_{<p}(u). Put v₀ = u, and v_{i+1} = θ(φ₀(v_i)) as long as φ₀(v_i) ∈ O.
   * The map τ = θ∘φ₀ is injective, and its values are multiples of q.
   * The v_i are therefore distinct. Suppose v_i = v_j with i < j and i minimal. If i ≥ 1, injectivity of τ gives v_{i−1} = v_{j−1}, against minimality. If i = 0, then u = v₀ is a value of τ and hence a multiple of q, which it is not.
   * Since S^q_k(L) is finite, the sequence stops at some v_s with φ₀(v_s) ∉ O. Put φ(u) = φ₀(v_s).
   * Along the chain m_q(v_i) | m_q(φ₀(v_i)) | m_q(v_{i+1}). Hence m_q(u) | φ(u). And m_p(u) = m_q(u), since q ∤ u and q, p are consecutive primes.
4. *φ is injective.* Values on q-divisible sources lie in O and are distinct. Values on the other sources lie outside O. If two such sources u, u\* have chains ending at the same φ₀-value, then injectivity of φ₀ and τ, followed backwards, makes the shorter chain end at the start of the longer one. That start is not a multiple of q, so both chains have the same length and u = u\*. ∎

**Corollary B.** Suppose (EX_{k−1}\*\*)(p′, ℓ, K) holds for every prime 3 ≤ p′ ≤ p, every ℓ and every window K. Then (M_k)(p, L, J) holds for all L and J. For k = 2 this gives (M₂) and hence, by Proposition A2(b), (H4) for p.

*Proof.* By induction over the primes.

* *Base.* For p = 2, S^2_k(L) = [2, L] and m_2 = 1, so any injection into J works.
* *Step.* Use Proposition B_k with the previous prime q. If L₁ = 0, there are no q-divisible sources and φ = φ₀. ∎

*Remarks.*

* For p′ = 3 (q = 2), m_2 ≡ 1, so N = ∅ and (EX_{k−1}\*\*)(3, ·) is (M_{k−1}) at 3. For k = 2 this follows from Lemma H by Proposition A1 with k = 1.
* With k = ∞ the proposition is a slight generalisation of Proposition 9.19: the displacement and the licence condition are measured with m_q instead of m_p, and the licences need not be smooth.
* No threshold structure is used anywhere: Corollary B gives (M₂) for all H and G.

**Lemma O (every sieve-piece decomposition sieves the source pieces heavily).** Let 𝒰 = {n : Ω_{<p}(n) ≥ 2}. This is the instance H = ∅ with G the complete graph with loops; for (H4) it is the case of equal weights and z ≤ θ < 2z. Partition 𝒰 into pieces C(d, Q) = {d·j : j ≥ 1, no prime of Q divides j}, where d is p-smooth and Q ⊆ P_{<p}. All the decompositions used so far are of this kind: the cores of Proposition F2′ for any order, decision trees, and the blocks of Propositions 9.22 and 9.23. For distinct primes a, b < p, let Q_{ab} be the sieving set of the piece that contains ab.

Then that piece is C(ab, Q_{ab}). It contains every source ab·t with t > 1 p-rough, and

 Σ_{a<b} |P_{<p} ∖ (Q_{ab} ∪ {a, b})| ≤ C(m, 3).

So on average over the C(m, 2) pairs, |Q_{ab} ∖ {a, b}| ≥ 2(m − 2)/3. The size order attains equality.

*Proof.*

* The piece containing ab is C(d, Q) with d | ab. Since d = d·1 lies in the piece, d ∈ 𝒰, so d = ab.
* Rough t is free of Q_{ab} ⊆ P_{<p}, so ab·t lies in this piece.
* For distinct a, b, c, the number abc lies in C(ab, Q_{ab}) if and only if c ∉ Q_{ab} (write abc = ab·c). The same holds for the other two pairs. Since abc lies in exactly one piece, at most one of "c ∉ Q_{ab}", "b ∉ Q_{ac}", "a ∉ Q_{bc}" holds.
* Summing over the C(m, 3) triples gives the inequality.
* In the size order, Q_{ab} = P_{<max(a, b)} ∖ {a}, and exactly one of the three holds for each triple. ∎

Consequence: some piece that contains sources is sieved by at least 2(m − 2)/3 primes. Whenever ⌊L/ab⌋ lies between p and the Jacobsthal number of ∏Q_{ab}, that piece is empty in some window while it contains sources. So for this instance no argument in which every piece pays for its own sources can work at such lengths. Surplus must be moved between pieces. (To get such a window, take J = {ab·k₀ + 1, …, ab·k₀ + L}; then J/(ab) = {k₀ + 1, …, k₀ + ⌊L/ab⌋} exactly, and k₀ can be chosen so that this window has no element free of Q_{ab}.) That is what the counting with Theorem D in `four/NOTES.md` tries to do, and what Proposition B does through the chains.

## 3. Refuted (by computation on actual integers)

* **(EX₁\*) and (EX₁\*=) are false** (`t4_ex1.py`, logs `t4_ex1_run1.log` and `t4_ex1_smallp.log`). Each window was decided exactly. Own hosts are used first, and then a maximum flow is computed on the actual smooth parts of the window elements. Using own hosts first loses nothing, by an exchange: suppose class n uses a displaced host b′ (licence w) while a host b with smooth part exactly n is unused, or is used displaced by a class m. Give b to n. In the second case give b′ to m with the licence w; this is allowed because m | n | n_{b′} | w.
  * In 2000 + 2000 windows with p ≤ 100 and ℓ ≤ 5000, (EX₁\*=) failed in 259 + 37 windows and (EX₁\*) in 183 + 4.
  * The smallest failures printed were p = 23, ℓ = 1487 for (EX₁\*=), and p = 29, ℓ = 2260 for (EX₁\*).
  * The unrestricted analogue (any p-smooth licence ≤ ℓ) never failed.
  * So licences that are smooth with at most two prime factors below q are too few. The weaker (EX₁\*\*), which also allows non-smooth licences, is what Proposition B uses.
* **Fixed-order certificates (known; recomputed).** With `m2lib.cert_order`, for threshold graphs (`t2_cert.py`, `t2_cert_thr.log`), the Theorem D certificate of Proposition F2′ falls short of the sources:
  * for the size order in 25 of 357 instances, by up to 1656 (p = 67, L = 60000, "anti-diagonal" threshold graph, weights increasing with the prime);
  * for the decreasing-weight order in 3, by up to 106;
  * for the decreasing-size order in 19.
  * The ratio LOSS/A (Theorem D loss over all pieces, against the allowance) reaches 1.22. The best of five orders never fails, with LOSS/A ≤ 0.81.
  * For random arbitrary graphs (`t2_cert_arb.log`, 332 instances) the size order never failed (LOSS/A ≤ 0.85).

## 4. Tested, not proved

| script | what | range | result |
|---|---|---|---|
| `t0_selftest.py` | the library against brute force on integers. Checks: sources, the exact window minimum (DFS over residues, with the CRT window rebuilt and recounted), Theorem D, the core decomposition | p ≤ 23, small L | all OK (`t0_selftest.log`) |
| `t1_exhaustive.py` | (M₂) for **every** (H, G), **every** window position (one full period ∏ q^{e_q}), every L ≤ Lmax; threshold and non-threshold graphs separately | p = 5, 7, 11; Lmax = 3000, 2000, 3000; about 4.2 million (instance, L) pairs with sources | **no failure.** Smallest ratio min hosts / sources: 1.47 (p = 5), 1.57 (p = 7), 1.63 (p = 11), in Lemma H instances (G = ∅) at large L. Smallest margin: p − 1 (one source). Largest deficit / allowance: 1/3 (p = 7, L = 30). Logs `t1_exh_p5.log`, `t1_exh_p7.log`, `t1_exh_p11_L3000.log` |
| `t3_adversarial.py` | (M₂) by coordinate descent over residues (5 restarts, plus x = 0 and x = −1); every minimum re-counted on the integers of the CRT window | 13 ≤ p ≤ 79, L ≤ 5000; 891 threshold and 1101 random-graph instances | **no failure.** Smallest ratio 1.68 (threshold) and 1.71 (arbitrary). Largest deficit δ = #([1,L] ∩ 𝒰) − (min hosts found), relative to the allowance A: 0.271 and 0.275. In all of the tightest cases A consisted of p-smooth numbers only (and L < 8p in all but one). Logs `t3_adv_thr.log`, `t3_adv_arb.log` |
| `t5_ex2.py`, `t5b_exact.py` | (EX₁\*\*). Windows: x = 0, x = −1, random, hostile (maximum class deficit), and "cover" (also maximising the number of elements with three or more prime factors below q). Decided exactly by an exchange argument plus maximum flow when the class q is empty (ℓ < pq). This decides the version in which licences come from W₂ ∖ N only, which implies (EX₁\*\*). Otherwise certified by a constructive heuristic: q-first allocation plus an exact flow for the rest | p ≤ 150, ℓ ≤ 8000; 2000 + 6000 + 3500 windows | **holds in all 11,500.** 9018 were decided exactly, the rest certified constructively. Of the exactly decided windows, 4384 needed licences. Up to 219 sources were displaced in one window (in `t5_ex2_run1.log`). Logs `t5_ex2_run1.log` (heuristic only, 3 inconclusive, all resolved in `t5b_exact_run1.log`), `t5b_exact_run1.log` to `t5b_exact_run3.log` |
| `t6_chain.py` | Proposition B₂ executed on actual integers. φ₀ for (M₂)_q by maximum flow; (φ₁, ψ) for (EX₁\*\*) explicitly; φ built by the chains of the proof. Checks: injective, values in J, m_p(u) \| φ(u), θ injective into S^q_2(L), m_q(h) \| m_q(θ(h)) | 5 ≤ p ≤ 31, L ≤ 6000; 229 windows (171 more skipped because ⌊L/q⌋ ≥ pq) | **all checks pass.** 387 licences used; 8858 sources routed through chains; chains up to length 4 (`t6_chain_run1.log`) |
| `t7_ex0.py` | the same scheme one level down: (EX₀\*\*), which would give the matching form of Lemma H. Windows chosen to make most elements have Ω_{<q} ≥ 2 | 13 ≤ p ≤ 400, ℓ ∈ (1.05p, 3p); 1200 windows | holds in all. Up to 88% of a window had Ω_{<q} ≥ 2, but never all (`t7_ex0_run1.log`) |

**Deficit against allowance.** This is the measurement asked for in step 2 of the plan.

* In every tested window, the true deficit δ of (M₂) was at most 0.33 of the allowance A = #{k ≤ L in 𝒰 : k p-smooth or Ω_{<p}(k) ≥ 3}. That figure is exact for p ≤ 11 and 0.275 in the adversarial runs.
* The Theorem D bound for the deficit, summed over the pieces of a fixed order, can exceed A (by up to 22% in the tests).
* So there is room of a factor 3 in reality. The loss comes entirely from bounding the pieces separately, as Lemma O predicts.

## 5. Where the proof stops

### 5.1 What remains

By Corollary B, (H4) for p follows from (EX₁\*\*) at all primes p′ ≤ p. I could not prove (EX₁\*\*). The hard part is the hosts, not the licences.

* *Licences are plentiful.* W₂ contains, for each q-smooth e with Ω(e) ≤ 2, about ℓ/e multiples of e (non-smooth ones included). After the right choice of hosts, the licence matching never failed.
* *Hosts are the hard part.* Each source class (1, and every prime r < p) must find hosts in K. A displaced host must satisfy Ω_{<q}(host) ≤ 2. So one needs lower bounds, in every window, for the number of elements of K/m with at most one or two further prime factors below q. That is a sieve lower bound for almost-primes in short windows, with exact constants. Theorem D gives exact lower bounds only for Q-free numbers (no prime factor in Q), and it loses |Q| + Λ per piece. Lemma O shows that this loss cannot be avoided piece by piece.
* *An exact Hall form exists only partly.* When the class q is empty (ℓ < pq), I have an exact reduction (the exchange argument in `t5_ex2.check_exact`): first use the non-displaced hosts, then solve a maximum flow from classes to q-parts e with Ω(e) ≤ 2 to licences. By the max-flow/min-cut theorem this turns (EX₁\*\*) into a finite family of inequalities, but I did not find a usable form of them. When c_q > 0, the classes 1, q and r compete for hosts of the form r·q^a, and the exchange argument breaks.

### 5.2 Why Proposition B alone probably cannot give all p (heuristic, not proved)

(EX₁\*\*)(p, ℓ, K) fails if some window K of length ℓ ≥ p has *all* its elements with three or more prime factors below q.

* The class 1 then has a source (the prime p itself, or a prime in [p, ℓ]).
* Every host is displaced, because its part below q is not 1.
* No host can be licensed, because its part below q has Ω ≥ 3, while a licence has Ω_{<q} ≤ 2.

*Counting.* If every c ∈ K has Ω_{<q}(c) ≥ 3, then

 3ℓ ≤ Σ_{c ∈ K} Σ_{r<q} min(v_r(c), 3) ≤ ℓ Σ_{r<q} (1/r + 1/r² + 1/r³) + 3π(q − 1).

This rules out such windows of length ≥ p only for p ≤ 41 (computed). Erdős–Rankin type constructions (fix the residues of the small primes, then cover the few remaining positions with the larger primes) should give such "triple covers" once Σ_{r<q} 1/r is comfortably above 3, which means astronomically large p. I have not constructed one, and my searches never produced even a double cover (Ω_{<q} ≥ 2 everywhere) of length ≥ p, for p ≤ 400.

(M₂) itself is not threatened by such windows: in (M₂) the hosts are unrestricted. The restriction comes only from the chain step: θ must land in the domain S^q_2(L) of φ₀. So Proposition B is a lossy reduction. A repair would have to carry a stronger hypothesis through the induction, for example (M₂) at q with a set of forbidden hosts (the hosts q φ₁(u₁) whose part below q has Ω ≥ 3). For that one needs a lower bound on the slack of (M₂), which I do not have.

### 5.3 Other routes tried and why they stop (sketches)

* *Peeling as in Proposition 9.23, with the weaker (M₂) block conditions.* For the decreasing order the block conditions become, for each prime q₀ < p:

 #{j ∈ K : no prime factor of j in (q₀, p)} ≥ Σ_{r ∈ {1} ∪ {primes ≤ q₀}} (Φ_p(⌊ℓ/r⌋) − 1)⁺.

 For q₀ = 2 the left side counts the numbers 2^a·(p-rough) in K. It is 0 in windows of the Jacobsthal length for the odd primes below p, while the right side is positive once ℓ ≥ p. So for large p this fails for every order (Lemma O is the order-free version). Not computed exactly; this is the same obstruction as for (M) at p = 19.
* *Inclusion–exclusion / Bonferroni.* The pair terms exceed the room once Σ_{r<p} 1/r > 1, so this has no chance.
* *Decomposing by the heaviest prime (threshold graphs).* The pieces become differences of two sieve counts with nested sieving sets. This needs upper bounds for windowed sieve counts, whose known form (Lemma H read as an upper bound) has an error #{k ≤ ℓ : P⁺(k) ∈ Q}, too large here.

## 6. Files (all in `attackA_four/`)

* `m2lib.py`: library. Contains instances (H, G), threshold instances from weights, window membership, `exact_min` (DFS over residues, exact over all windows), `local_min`, z₀, Λ, the Theorem D bound, cores for any order, and `cert_order`.
* `t0_selftest.py` → `t0_selftest.log`
* `t1_exhaustive.py` → `t1_exh_p5.log`, `t1_exh_p7.log`, `t1_exh_p11_L3000.log`
* `t2_cert.py` → `t2_cert_thr.log`, `t2_cert_arb.log`
* `t3_adversarial.py` → `t3_adv_thr.log`, `t3_adv_arb.log`
* `t4_ex1.py` ((EX₁\*), (EX₁\*=), and the hostile window search `hostile_x`) → `t4_ex1_run1.log`, `t4_ex1_smallp.log`
* `t5_ex2.py` ((EX₁\*\*): heuristic `check`, exact `check_exact` for c_q = 0, `check_qfirst`) and `t5b_exact.py` → `t5_ex2_run1.log`, `t5b_exact_run1.log`, `t5b_exact_run2.log`, `t5b_exact_run3.log`
* `t6_chain.py` (Proposition B₂ built explicitly) → `t6_chain_run1.log`
* `t7_ex0.py` ((EX₀\*\*)) → `t7_ex0_run1.log`

Every run used at most 4 worker processes and finished in under 3 minutes; no process is left running.
