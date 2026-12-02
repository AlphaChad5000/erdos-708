# The dense case (largest element only slightly larger than n): what was tried

*12 November 2026, afternoon. Working notes. No theorem here; nothing is refereed. The experiments are small and say so.*

Setting: A is a set of n integers in [2, M] with M = c·n, c ≥ 2 a constant or a slowly growing function; I is a window of length M.

## 1. The form of the question

Let v(a) = a / P⁺(a) (remove the largest prime factor) and join a to b ∈ I when v(a) | b. If all of A except δ elements can be matched to distinct b, then g(A, x) ≤ 2n + δ·log₂ M (Lemma M of the note). By Hall's theorem with deficiency, what is needed is, for every set 𝒰 of positive integers closed under taking multiples:

  (Γ⁺ₙ)  #{b ∈ I : b ∈ 𝒰} ≥ min( n, #{a ≤ M : v(a) ∈ 𝒰} ) − o(n / log n).

So only the up-sets with fewer than n multiples in the window matter. Written over the "cores" of 𝒰 (elements m of 𝒰 with m/P⁺(m) ∉ 𝒰), the difference of the two counts is Σ over cores m of [ (number of P⁺(m)-rough i with m·i ∈ I) − (number of P⁺(m)-rough i ≤ M/m) + 1 ]: the tree formula of Section 9.9 with every core given an allowance of exactly one. (Rough here means: all prime factors ≥ P⁺(m).)

The statement without the "min(n, ·)" is false: for the whole set [2, M] the matching falls short in special windows (already recorded in Section 6 of the note for this choice of facet).

## 2. Three things that are now clear

* **Random placement cannot work in the dense case.** Placing n items independently into their multiples among M = c·n places produces of the order of n/(2c) collisions whatever the distribution (it is the birthday effect: the sum of squared loads is at least n²/M). So for bounded c a proof needs a real matching argument; the method of `split/NOTES.md` only reaches M ≥ n·(log n)^K at best, and there it meets the obstacle described in that file.
* **The demand is thin by a logarithm.** The elements with v(a) = v are v times a prime, so a value v with k multiples in the window is used by at most about 1.26·k/log k elements. A second-moment bound then gives Hall's condition for all the values in one dyadic range (Y/2, Y]: the window contains at least about 1.64·M/log Y multiples of them, against a demand of about 0.69·M/log(M/Y), which is enough for Y < M^0.7. For families spread over many scales the second moment is too weak (the multiples overlap too much), and for families containing small values trivial counting works; the argument that interpolates between the two is what is missing. That gap is the same one as in Statement (M).
* **A sieve cannot be used class by class.** Asking each class to use only hosts whose cofactor has no small prime factor removes all conflicts between classes, but then one needs many such cofactors in windows shorter than the square of the sieving limit, which no sieve gives (and which may be false). Sieving only up to a small power of the window length keeps the sieve accurate but brings the conflicts back, between classes whose ratio has only large prime factors. I did not find a choice of parameters for which the simple uniform assignment has all loads below 1.

## 3. Experiment: which sets can fall short? (`facet_hall.py`, `facet_ratio.py`)

Graph a ~ b iff v(a) | b, all of [2, M], windows centred on a common multiple of everything.

| M | offset of the centre | unmatched elements | largest ratio \|X\| / \|N(X)\| over all sets X | size of the sets attaining the bounds |
|---|---|---|---|---|
| 2,000 | 0, 1, 1,999 | 0 | — | — |
| 2,000 | 1,000 | 7 | below 1.008 | 1,695 elements (0.85 M) |
| 2,000 | 666 | 9 | not computed | reachable sets ≥ 1,687 elements |
| 6,000 | 0, 1, 5,999 | 0 | — | — |
| 6,000 | 3,000 | 46 | below 1.016 | 4,472 to 4,784 elements (0.75 to 0.80 M) |
| 6,000 | 2,000 | 32 | not computed | reachable sets ≥ 4,441 elements |

What this shows: in these windows every violating set that the minimum-cut computation finds has at least three quarters of all the numbers up to M, and no set at all has more than 1.6% more elements than hosts. What it does not show: that no small violating set exists. The computation only finds the sets that are optimal for some price per host; for M = 2,000 it excludes violating sets with fewer than 188 hosts, and nothing in between is certified. Only centred windows were tried.

This is consistent with (Γ⁺ₙ) holding with no loss at all for n ≤ M/2, which is what the note's earlier tests suggested, and it is not a proof of anything.

## 4. Assessment

The dense case is where the known lower-bound constructions live (products of two primes near √M, with M of order n·log² n), and it is the part of the problem that none of the tools developed so far reaches: the hinge route needs Statement (M) there, the split route needs a true matching, and both come down to Hall's condition for families of integers spread over many scales, with a loss of at most o(n/log n). I did not find a new idea for that step in this session.
