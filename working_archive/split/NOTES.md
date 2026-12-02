# A second route: split every element in two and give the parts distinct multiples

*12 November 2026. Working notes; nothing here is refereed or in the main note. Lemma S and Lemma C are short and proved below; everything after them is experiment or heuristic and is marked as such.*

A is a set of n integers ≥ 2 with largest element M, I = {x+1, …, x+M}. For v ≤ M put k_v = ⌊M/v⌋; I contains at least k_v multiples of v.

## Lemma S (distinct hosts give 2n, with a defect term)

Write each a ∈ A as a = d_a·e_a (a part equal to 1 is ignored). Suppose all parts except δ of them can be given pairwise distinct elements of I, each part dividing its element. Then g(A, x) ≤ 2n + δ·log₂ M.

*Proof.* Let H be the set of hosts and r_p the total p-adic valuation of the parts without a host. As in the proof of Lemma M (Section 6 of the note): Σ_{b ∈ I} v_p(b) ≥ v_p(M!) ≥ Σ_{a ∈ A} v_p(a), and the hosted parts use at most v_p(b) units at distinct elements b, so the units of p still free in the window are at least r_p. Put each missing unit on a free unit. B = H together with the elements that receive a unit has ∏A | ∏B and |B| ≤ 2n + Σ_p r_p ≤ 2n + δ log₂ M. ∎

No linear programme, no hinge inequality and no smoothness assumption is involved; with δ = 0 the bound is the exact 2n.

## Lemma C (random cyclic shifts)

Let the distinct values of the parts be v, with multiplicities μ_v ≤ k_v, and let c(v, v′) ≤ ⌊M/lcm(v, v′)⌋ + 1 be the number of common multiples of v and v′ in I. Then there is an assignment of hosts in which parts of equal value get distinct hosts and the number of pairs of parts of different value that share a host is at most

  E = Σ_{v < v′} μ_v μ_{v′} c(v, v′) / (k_v k_{v′})  ≤  ½ (Σ_v μ_v / k_v)² + Σ_{v < v′, lcm ≤ M} μ_v μ_{v′} · 4 gcd(v, v′)/M.

Hence, by Lemma S, g(A, x) ≤ 2n + E·log₂ M.

*Proof.* For each value v list the first k_v multiples of v in I as b_0, …, b_{k_v − 1}, choose ξ_v uniformly in {0, …, k_v − 1}, independently for different v, and send the i-th part of value v (i < μ_v) to b_{(i + ξ_v) mod k_v}. Parts of equal value get distinct hosts, and each part's host is uniform on its list. Two parts of values v ≠ v′ share a host with probability at most c(v, v′)/(k_v k_{v′}). So the expected number of colliding pairs is at most E, and some choice of the shifts does at least as well. Removing one part from each colliding pair leaves at most E parts without a host. For the second bound use c ≤ 1 when lcm > M, c ≤ 2M/lcm when lcm ≤ M, and 1/k_v ≤ 2v/M. ∎

(If some μ_v exceeds k_v, which can only happen through a = v², count the excess as parts without a host.)

## What this gives, and what it does not

* If every a ∈ A has a divisor in [a·2n/M, M/2n] the two parts have at least 2n multiples each and can be placed greedily; for sets with all prime factors below 2n that is the case when M ≥ 8n³. This is the argument behind the 8n³ theorem in Chen's repository.
* Lemma C replaces "at least 2n multiples" by a second-moment condition. With balanced parts (both about √a) the first term of E is O(n³/M), so it is negligible once M is somewhat above n². The second term is small when the parts of different elements rarely share a large common divisor.
* **Where it is lost (heuristic, not a theorem).** The second term can be of order n when many elements share a large common divisor g and their parts are different multiples of g, and one of these values is used by almost all of its multiples. Then independent shifts collide, although a perfect assignment exists. After dividing by g this is the same problem for a *dense* set: n′ numbers among the first M′ integers with M′ only slightly larger than n′. So long windows are not a separate, easier case in general: a long-window instance can contain a dense short-window instance scaled up. This points to the dense case (M ≤ n^(1+o(1))) as the core of what is left.

## Experiment (`split_sdr.py n seed`)

n = 200, each element split at its divisor closest to its square root (a fixed rule, no optimisation), maximum matching of all parts to distinct multiples. Sets: 2n-smooth numbers in the top half of [1, M]; arbitrary 2n-smooth numbers; multiples of one number g ("cluster"); products of three primes near M^(1/3). Windows: random position; a window containing a common multiple of all the parts ("centre"); a window starting at such a multiple.

Result: for M = n^1.5, n^1.8, n^2, n^2.3, n^2.7, no part was left without a host in any of the 48 runs (so g(A, x) ≤ 2n there, exactly). For M = n^1.2: no part left in 6 of 9 runs, and 1, 10 and 7 parts left in the other three (two of them centred windows), with this fixed splitting rule.

This is a small sample (one n, one seed, three kinds of window); it is evidence that distinct hosts usually exist, not a proof, and the centred windows are not known to be the worst.
