# Where the cost really is, and a proof for numbers with at most three prime factors

*12 November 2026, evening. Working notes; nothing here is refereed. Section 2 is a proof that uses Theorem D and Lemmas 9.12 and 9.13 of the note; Sections 1 and 4 are experiments.*

Notation as in the note: A has n elements, largest M; I is a window of length M; τ*(S) is the fractional cover number of S (the linear programme of Section 3), and g(S, x) < τ*(S) + (number of primes involved).

## 1. Experiment: the most expensive sets, by density (`lpworst.py`)

For a fixed window the worst set of size n was searched by alternating between the linear programme and its prices (start from several sets, replace the set by the n numbers of largest weight, repeat). M = 1,500 and 4,000.

| window | n = M/2 | M/5 | M/20 | M/60 | M/150 | M/400 |
|---|---|---|---|---|---|---|
| random position | 1.03 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| multiples of different primes kept apart | 1.01 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| all primes centred on one element (two runs) | 1.04 | 1.09, 1.05 | 1.02 | 1.33, 1.21 | 1.23, 1.08 | 1.20, 1.10 |

(Entries: largest τ*/n found. In the last row the centre carries only the forced power of each prime.) The sets reaching 1.2 to 1.33 are products of two primes near √M.

Reading: **for dense sets the cost found is about n, not 2n.** The ratio moves towards 2 only for sparse sets of products of two primes, in a window where all the prime multiples that matter fall on one element. This is the Erdős–Surányi situation (n of the order of M/log² M). So the statement at the end of `dense/NOTES.md`, that the dense case is the core, was wrong: the dense case has about a factor 2 to spare, and the bound 2n is tight only for sparse sets of numbers with few prime factors. The search is a local one on small M, so "about n" is an observation, not a bound.

Two elementary facts that fit this picture:

* g(A, x) ≤ Σ_a Ω(a) always (supply every prime separately), so numbers with at most two prime factors never cost more than two.
* y_b = max over primes r | b of θ_r, with θ_r = (units of r needed)/(units of r in the window), is always a feasible fractional cover. Its cost is n for a random dense set, 2n for all multiples of one number and for products of pairs of primes, and about u·n for the set of all M^(1/u)-smooth numbers; so it is not enough in general.

## 2. Proposition T: sets of numbers with at most three prime factors

**Proposition T (not refereed).** Let Y ≥ 3 with Y − π(Y − 1) ≥ 2n. Suppose every element of A all of whose prime factors are below Y has at most three prime factors, counted with multiplicity. Then g(A, x) < 2n + π(Y − 1) for every x. In particular g(A, x) ≤ 2n + O(n/log n) for every set A of integers with Ω(a) ≤ 3.

**Lemma H (prime-generated up-sets; the "small theorem" of the earlier entries, with its proof).** Let p be a prime, H a set of primes below p, L ≥ 1 and J a set of L consecutive positive integers. Then
 #{c ∈ J : some prime of H divides c} ≥ #{u ≤ L : some prime of H divides u, and u has a prime factor ≥ p}.

*Proof.* Let Z_H(K) be the number of elements of K with no prime factor in H and z₀(ℓ; Q) the number of u ≤ ℓ with no prime factor in Q. Sorting by the smallest prime of H that divides: Z_H(J) = L − Σ_{a ∈ H} Z_{H<a}(J/a) and z₀(L; H) = L − Σ_{a ∈ H} z₀(⌊L/a⌋; H_{<a}). J/a contains ℓ_a = ⌊L/a⌋ consecutive integers, so by Theorem D and Lemma 9.8, Z_{H<a}(J/a) ≥ z₀(ℓ_a; H_{<a}) − n_a − Λ(ℓ_a; H_{<a}), with n_a = |H_{<a}|; it is also ≥ 0. Hence
 Z_H(J) ≤ z₀(L; H) + Σ_{a ∈ H} min( z₀(ℓ_a; H_{<a}), n_a + Λ(ℓ_a; H_{<a}) ).
Each term is at most min(z₀, n_a) + U(ℓ_a; H_{<a}) (Lemma 9.12). As in Lemma 9.13: the min(z₀, n_a) units go to the numbers a·v with v among the first elements of V = {v ≤ ℓ_a : all prime factors of v below a, at most one prime of H divides v} (which has at least that many elements: all v ≤ ℓ_a free of H_{<a} if ℓ_a < a; 1 and the n_a primes of H below a if ℓ_a ≥ a), and the U units go to a·∏D·v as in Lemma 9.13 with D ⊆ H_{<a}, |D| ≥ 2. All images are ≤ L, their largest prime factor is a, and k/a has at most one prime of H in the first kind and at least two in the second; so they are distinct for a fixed a, and different a give different largest prime factors. Therefore Σ_a min(…) ≤ #{k ≤ L : P⁺(k) ∈ H}, and every such k is p-smooth and divisible by a prime of H. So Z_H(J) ≤ z₀(L; H) + #{u ≤ L : u is p-smooth and some prime of H divides u}, which is the claim. ∎

*Proof of Proposition T.* By the proof of Theorem R with c = 2 it is enough to show, for the set S of elements of A with all prime factors below Y and every weight w with 0 ≤ z ≤ 1, that Σ_{a ∈ S} (w(a) − 2)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺. By Steps 1 and 2 of the proof of Theorem G the right side is Σ_{p, j} Σ_{c ∈ I/p^j} ℓ(w_{<p}(c) + (j − 1) z_p, z_p), all terms ≥ 0.
Let a ∈ S. If Ω(a) ≤ 2 then w(a) ≤ 2. Let a = r₁ r₂ r₃ with primes r₁ ≤ r₂ ≤ r₃. Then (w(a) − 2)⁺ ≤ (z_{r₁} + z_{r₂} − 1)⁺ = ℓ(z_{r₁}, z_{r₂}), the term of the second prime.
*Case r₁ = r₂ = p.* The term is ℓ(z_p, z_p), a = p²·r₃ and the numbers r₃ = a/p² are distinct and ≤ M/p². On the other side Σ_{c ∈ I/p²} ℓ(w_{<p}(c) + z_p, z_p) ≥ ⌊M/p²⌋·ℓ(z_p, z_p), because ℓ does not decrease in its first argument. So the terms (p, 2) of the window cover these elements.
*Case r₁ < r₂ = p.* The term is ℓ(w_{<p}(u), z_p) with u = a/p = r₁ r₃, w_{<p}(u) = z_{r₁}; these u are distinct, ≤ L = ⌊M/p⌋, and have the prime factor r₃ ≥ p. Write ℓ(s, z_p) as the measure of the θ in (1 − z_p, 1) with s > θ. For such θ ≥ 0 let H = {r < p : z_r > θ}. A source u counts at θ only if r₁ ∈ H, and every c with a prime factor in H has w_{<p}(c) > θ. So by Lemma H, applied to L consecutive elements J of I/p, #{c ∈ J : w_{<p}(c) > θ} ≥ #{sources u with z_{r₁} > θ}. Integrating over θ, the terms (p, 1) of the window cover these elements.
The two cases use different pairs (p, j), and each a uses one term. ∎

Check by linear programme (`omega3.py 4000 3 3`): searching for the worst sets among the 2,677 numbers up to 4,000 with at most three prime factors, the largest τ*/n found was 1.41 (centred windows), 1.00 in the other windows; never above 2.

## 3. What this suggests: the difficulty is indexed by the number of prime factors

In the proof of Theorem G, the term of the i-th prime factor of a is compared through a prefix with i − 1 prime factors, and the last term is dropped. So an element with k prime factors only needs matching statements for up-sets generated by numbers with at most k − 2 prime factors:

* k ≤ 2: nothing is needed.
* k = 3: up-sets generated by primes. Done above (Lemma H).
* k = 4: up-sets generated by primes and by products of two primes, of threshold type ("z_r > θ, or z_r + z_{r′} > θ"). **This is the first open case**, and it is a statement about a threshold graph on the primes. It is not proved.

The extremal examples have k = 2. Dense sets consist of numbers with many prime factors and seem to have room to spare (Section 1). So the open territory is: sparse sets of numbers with four or more prime factors.

## 4. A reduction that fails (`cocentre.py`)

Every window is described by the positions of the elements with the largest power of each prime. If the windows in which all these positions coincide were always the worst for the hinge sum, the hinge inequality would become a statement about the integers up to M only. They are not: for random weights on two to four primes and M ≤ 30, the co-centred windows attained the minimum of the hinge sum in only 9 of 150 cases (the hinge inequality itself held in all 150, over all windows).
