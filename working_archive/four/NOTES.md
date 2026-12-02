# The four-factor case: reduced to one statement, tested, not proved

> **Correction of 12 November 2026 (read this first; details in Section 7).** The inequality (★) of Section 3 is **false for some weights.** Example: p = 43, L = 410, weights rising slightly with the prime, all pairs above the threshold: the weight-ordered certificate guarantees 10 hosts and there are 20 sources (`why4.py`). The tests of Section 4 did not contain weights that increase with the size of the prime, so "no failure" there was an artefact of the test families. Statement (H4) itself is not affected by this (in that example every one of 3,000 random windows has at least 241 hosts). What survives: the certificate can be built for **any** order of the primes, and in all 1,731 cases tested some one of four orders was enough; no single order always works and I have no rule for choosing it. Sections 3 to 6 are left as written and must be read with this in mind.

*11 November 2026, 23:30 by the machine clock (written after the notes in `lpscan/`, which carry the label "12 November"). Working notes. Nothing here is refereed. Section 1 is a short reduction with a proof; Section 2 states the one statement that is left; Sections 3 and 4 are a certificate and tests; Section 5 says where the proof attempt stops. **The four-factor case is not proved.***

Notation as in `lpscan/NOTES.md` and the note: weights 0 ≤ z_r ≤ 1 on primes, w(k) = Σ z_r v_r(k), w_{<p} the same sum over the primes below p, Ω_{<p}(k) the number of prime factors of k below p with multiplicity, ℓ(s, z) = (s + z − 1)⁺ − (s − 1)⁺.

## 1. Reduction

**Statement (H4).** Let p be a prime, z_r ∈ [0, 1] for the primes r < p, 0 ≤ θ < 1, L ≥ 1 and J a set of L consecutive positive integers. Then

 #{c ∈ J : w_{<p}(c) > θ} ≥ #{u ≤ L : u has a prime factor ≥ p, Ω_{<p}(u) ≤ 2, w_{<p}(u) > θ}.

**Proposition F (not refereed).** If (H4) holds for all p, z, θ, L, J, then Proposition T holds with "at most three prime factors" replaced by "at most four": g(A, x) < 2n + π(Y − 1) whenever every element of A with all prime factors below Y has at most four prime factors and Y − π(Y − 1) ≥ 2n.

*Proof.* As in the proof of Proposition T it is enough to show Σ_{a ∈ S} (w(a) − 2)⁺ ≤ Σ_{p, j} Σ_{c ∈ I/p^j} ℓ(w_{<p}(c) + (j − 1) z_p, z_p). Elements with at most three prime factors are treated there. Let a = r₁ r₂ r₃ r₄ with r₁ ≤ r₂ ≤ r₃ ≤ r₄ and x_i = z_{r_i}. Since x₄ ≤ 1,

 (w(a) − 2)⁺ ≤ (x₁ + x₂ + x₃ − 1)⁺ = ℓ(x₁, x₂) + ℓ(x₁ + x₂, x₃).

Give the first term to the pair (p, j) with p = r₂ and j = 1 or 2 according as r₁ < r₂ or r₁ = r₂, and the second to p = r₃ with j = 1 + (number of i < 3 with r_i = r₃). Each a uses each pair (p, j) at most once, with the source u = a/p^j ≤ ⌊M/p^j⌋, and different a give different u.

* (p, 3): u = r₄ ≥ p, term ℓ(2z_p, z_p). Every c ∈ I/p³ contributes at least this (ℓ does not decrease in its first argument), and I/p³ has at least ⌊M/p³⌋ elements.
* (p, 2): u has a prime factor ≥ p and at most one prime factor r₁ below p; its term is ℓ(w_{<p}(u) + z_p, z_p). Write the terms as measures of the θ ∈ (1 − z_p, 1) with w_{<p}(·) + z_p > θ. If θ < z_p every element of the window counts. If θ ≥ z_p a source counts only if z_{r₁} > θ − z_p, and Lemma H with H = {r < p : z_r > θ − z_p} gives enough window elements.
* (p, 1): u has a prime factor ≥ p and one or two prime factors below p; its term is ℓ(w_{<p}(u), z_p), the measure of the θ ∈ (1 − z_p, 1) with w_{<p}(u) > θ. The window term is the measure of the θ with w_{<p}(c) > θ. This is (H4). ∎

So the only new ingredient is (H4) for sources with two prime factors below p. With one prime factor below p it is Lemma H.

## 2. The shape of (H4)

Call a prime r < p *heavy* if z_r > θ and *light* otherwise. A source is r·t with r heavy, or r·s·t with r heavy and s any prime below p, or r·r′·t with r, r′ light and z_r + z_{r′} > θ; in each case t > 1 has all prime factors ≥ p. So (H4) is a statement about the threshold graph on the light primes (r ~ r′ when z_r + z_{r′} > θ, loops allowed) together with the set of heavy primes.

## 3. A certificate from Theorem D (`cert4.py`, `cert4b.py`, `slack4.py`)

Order the primes of positive weight by decreasing weight (ties: increasing size). Count only the window elements c whose heaviest prime factor h is heavy (*piece* h: c = h·j with j free of the primes before h in the order), or whose two heaviest prime factors r, r′ are light with z_r + z_{r′} > θ (*piece* (r, r′), r′ the later one: c = r r′ j with j free of the primes before r′). The pieces are disjoint and consist of hosts. For a piece with core n (n = h or r r′), Q_n the primes before the last prime of the core, ℓ_n = ⌊L/n⌋, Theorem D and Lemma 9.8 give at least max(0, z₀(ℓ_n; Q_n) − |Q_n| − Λ(ℓ_n; Q_n)) elements. Let CERT4 be the sum of these bounds. Then every window of length L has at least CERT4 hosts, and (H4) holds whenever CERT4 ≥ number of sources.

**A statement without windows.** Every source lies, as an integer up to L, in exactly one piece, and the number of integers up to L in piece n is z₀(ℓ_n; Q_n). So CERT4 ≥ sources is the same as

 (★) Σ_n min( z₀(ℓ_n; Q_n), |Q_n| + Λ(ℓ_n; Q_n) ) ≤ #{k ≤ L in some piece : k is p-smooth or Ω_{<p}(k) ≥ 3}.

(★) involves only the integers up to L. **(★) implies (H4). (★) is not proved.**

Two facts that are proved and cut the problem down:

* A piece with ℓ_n < p contains no source (a source is n·t with t ≥ p). So only the pieces with n ≤ L/p need an argument; for the others "at least 0 hosts" is enough.
* If there are no light pairs, (★) is Lemma H.

The order matters: with the same construction but the primes in increasing or decreasing order of size, the certificate fails often (`cert4b.py`: 101 and 18 failures in 1,227 cases). Those size-ordered versions leave out hosts, so this says nothing against (H4).

## 4. Tests

| script | what | cases | result |
|---|---|---|---|
| `cert4.py 1 400 3000` | CERT4 against sources, p ≤ 53, L < 3,000, five families of weights | 1,502 | no failure; smallest CERT4 − sources 10 |
| `cert4b.py` (two runs) | the same, p ≤ 100, L < 40,000 | 1,227 | no failure; smallest ratio CERT4/sources 1.556 |
| `slack4.py` (eq, rand, mix) | (★) directly, p ≤ 60, L = p^e, 1 ≤ e ≤ 4.2 | 2,348 | no failure; largest left side / right side of (★): 0.85 |
| `tight4.py 1 400 200 2.6` | CERT4 against sources, p ≤ 200, L = p^e, 1 ≤ e ≤ 2.6 | 2,405 | no failure; smallest ratio 1.69 |
| `direct4.py 1 120 400` | (H4) itself on **every** window position (one full period), p = 7, 11, 13, L < 400 | 607 | (H4) never fails; smallest (true minimum of hosts − sources) 8; the certificate never exceeds the true minimum |

In every tested case the certificate guarantees at least about 1.5 times as many hosts as there are sources. The tests cover small parameters only (p ≤ 200, L ≤ 400,000, weights in twelfths). They are evidence, not a proof.

## 5. Where the proof attempt stops

For Lemma H the corresponding inequality was proved by an injection: each unit of possible loss in piece a is sent to a number a·(…) whose largest prime factor is a, so different pieces cannot collide. For (★) I tried the same with images n·s (s ∈ Q_n) and n·∏D·v (Lemma 9.13). It fails as it stands:

* **Collisions are real.** Let a, b, c be light primes, c the lightest, with b ~ c (then a ~ c and a ~ b too). Piece (a, c) can lose one element because of the prime b, and piece (b, c) can lose one because of a; both natural images are the single number abc. This is not an artefact of the bookkeeping: one window element divisible by abc is missing from both pieces. That element is itself a host in piece (a, b), and when abc > L it is an *extra* host there, which the piece-by-piece use of Theorem D does not see.
* **The core is not recoverable from the image.** In k = r r′·∏D·v the primes of D and one prime of v are heavier than r′, and r may be anywhere among them. With the size order of Lemma H the largest prime factor identifies the piece; with the weight order nothing as simple does, and Theorem D's own recursion is in size order inside each Q_n.

So a proof of (★) needs either a counting argument that works on average (the tests show a factor of at least 1.5 to spare in CERT4, so a cruder argument may exist), or a version of Theorem D for the whole threshold up-set at once that keeps track of the extra hosts. I found neither.

**A second lead, not followed up.** If the primes of a are ordered by decreasing weight, x₁ ≥ x₂ ≥ x₃ ≥ x₄, then (w(a) − 2)⁺ ≤ Σ_{i=2,3,4} (x₁ + x_i − 1)⁺ (elementary; checked on the grid of twenty-fourths, no equality with a positive left side). Each term on the right involves only the heaviest prime of a, so with the weight-ordered form of Theorem G the four-factor case would need only up-sets generated by single primes. The price: the sources are then all u with two or three prime factors and a heavy prime, not only those with a large prime factor, so Lemma H does not apply and the room has to come from numbers with one or with at least four prime factors. The matching statement this leads to was neither tested nor proved.

## 6. Status

* Proved (unrefereed, short): Proposition F, the reduction of the four-factor case to (H4); the reduction of (H4) to the window-free inequality (★).
* Tested, not proved: (★) and (H4).
* Even with (H4), the result would be g(A, x) ≤ 2n + O(n/log n) only for sets whose smooth elements have at most four prime factors. Each further prime factor needs a new statement of this kind; the general case is the open problem.

## 7. Correction and extension (12 November 2026): the order of the primes

**(★) fails.** Take all primes below p, weights that increase with the prime, and θ so that every pair is above the threshold and no prime is heavy. The up-set is {at least two prime factors below p}, the same as for equal weights, but the weight order is now the decreasing order of size, and the pieces of the small primes are sieved by all larger primes. `order4.py`: the certificate is below the number of sources for p = 43, L = 410 (10 against 20) and p = 61, L = 718 (18 against 45); with the increasing order it is 185 and 340. `why4.py` records the first instance; the fewest hosts in 3,000 random windows there is 241, so (H4) is far from failing; only the certificate is lossy.

**Proposition F2′ (any order; not refereed).** Let ≺ be any total order of the *relevant* primes below p (heavy, or light with at least one partner; the other primes never matter). Sort the relevant prime factors of c, with multiplicity, by ≺; the *core* of c is the shortest initial product that contains a heavy prime or two primes of total weight > θ, if there is one. The sets 𝒞_g = {g·j : j free of the primes before the last prime of g} for the cores g are disjoint, consist of hosts, and contain every source (a source has at most two prime factors below p, so its core is its whole relevant part). Hence, exactly as in Proposition F2, every window of length L has at least CERT(≺) = Σ_g max(0, z₀(ℓ_g; Q_g) − |Q_g| − Λ(ℓ_g; Q_g)) hosts, and **(H4) holds for an instance as soon as CERT(≺) ≥ sources for one order ≺.** For the weight order this is CERT4. For other orders some hosts are not counted, which only lowers the bound.

**Tests (`gen4.py`, four runs, 1,731 instances with sources; p ≤ 160, L ≤ 200,000; real weights: increasing, decreasing, random, two levels, V-shaped).**

| order | instances where it falls short |
|---|---|
| W: decreasing weight | 119 (all with weights increasing in the prime, two levels, or V-shaped) |
| S: increasing size | 56 |
| SD: decreasing size | 320 |
| HS: heavy by size, then light by size | 54 |
| best of the four | **0** |

So in every tested instance (H4) is certified by one of four orders, but which one varies, and I have no rule.

**What this means for a proof.**

* There is no single window-free inequality of the form (★) to prove. A proof along these lines needs a rule that picks the order from the weights, and then an inequality for that rule. I have neither.
* The reason every fixed order fails is the one met before for Statement (M): a piece whose sieving set Q contains many small primes and whose length is not much larger than p gets nothing from Theorem D, although in every actual window it has about as many elements as expected. Its sources must be paid for by other pieces, and a worst-case bound piece by piece cannot move that surplus. With sources restricted to two prime factors below p there is more surplus around than in (M), which is why some order always worked at these sizes; the mechanism that would prove it is the same missing one.
* A two-level use of Lemma H (sort by the first prime r, then apply Lemma H inside J/r to the partners of r) does not work either: it would need "#{j in a window free of Q and divisible by a prime of H} ≥ #{y·t ≤ ℓ : y ∈ H, t > 1 with all prime factors ≥ p}" for disjoint Q, H, and that can fail when Q is nearly all primes below p (it is then a statement about numbers with almost no small prime factor in a window, where shortfalls are known to occur).

**Status after this section.** Proposition F (the reduction to (H4)) is unaffected. (H4) is not proved and not refuted; it passed every direct test. (★) is refuted as a general statement. The four-factor case needs the same kind of idea that the full problem needs, in a setting with more room.
