# Text under review

You are asked to referee the proof of **Theorem S″** in Part C. Parts A and B are what it relies on.

## Setting and notation

A is a finite set of n integers ≥ 2 with largest element M. x ≥ 0 is an integer and I = {x+1, …, x+M} is the *window* (M consecutive positive integers; its length equals max A). g(A, x) is the least |B| over B ⊆ I with ∏A dividing ∏B, and g(n) is the maximum of g(A, x) over all A with |A| = n and all x.

* For an integer d ≥ 1, 𝒜(d) is the set of multiples of d in I. It has ⌊M/d⌋ or ⌈M/d⌉ elements.
* A *facet* of k is k/p for a prime p | k.
* P⁺(k) is the largest prime factor of k.
* For X ⊆ A, N(X) is the set of window elements adjacent (in the graph Γ defined below) to at least one element of X.
* Hall's theorem: Γ(A, I) has a matching saturating A if and only if |N(X)| ≥ |X| for every X ⊆ A.

## Part A. The graph and Lemma M

**Definition.** For k ≥ 2 and a window element b, write k ~ b if k / gcd(k, b) is 1 or a prime. Equivalently, b is a multiple of k/p for some prime p | k: the element b contains all of k except at most one prime factor. Let Γ(A, I) be the bipartite graph of this relation between A and I.

**Lemma M (matching gives 2n).** If μ : A → I is injective with a ~ μ(a) for every a ∈ A, then there is B ⊆ I with |B| ≤ 2|A| and ∏A | ∏B. More generally, if μ is only defined on A′ ⊆ A, then g(A, x) ≤ 2|A′| + Σ_{a ∉ A′} Ω(a) ≤ 2n + (n − |A′|) log₂ M.

Here I has length M = max A; any length at least max A works.

*Proof.* Put g_a = gcd(a, μ(a)). For a prime p the window has Σ_{b ∈ I} v_p(b) ≥ v_p(M!) ≥ Σ_{a ∈ A} v_p(a) units of p: the first inequality because (x+1)⋯(x+M)/M! is a binomial coefficient, the second because A consists of distinct integers in [2, M], so ∏A | M!. The parts g_a use v_p(g_a) ≤ v_p(μ(a)) units at the distinct elements μ(a). What is still owed at p is r_p = Σ_a (v_p(a) − v_p(g_a)), which is the number of a whose missing prime is p. What is still free at p is Σ_b v_p(b) − Σ_a v_p(g_a) ≥ r_p. So the r_p missing units can be placed on free units, one unit each. Let B be μ(A) together with every element that receives a unit. Then B supplies every prime in full, and |B| ≤ |A| + Σ_p r_p ≤ 2|A|. For unmatched elements place all Ω(a) units the same way. ∎

## Part B. Sets of 11-smooth numbers (Section 7.1 of the source)

**Lemma Sm.** Let X be a finite set of integers ≥ 2 all of whose prime factors lie in {2, 3, 5, 7, 11}, and let W be a set of consecutive positive integers with |W| ≥ max X. Then there is an injection μ : X → W with k ~ μ(k) for every k ∈ X.

Note that there is no restriction on |X| or on max X.

*Notation.* p₁, …, p₅ = 2, 3, 5, 7, 11. For 0 ≤ i ≤ 5 put Q_i = p₁ ⋯ p_i (Q₀ = 1) and R_i = {p_{i+1}, …, p₅}. Let s_i(L) be the number of integers in [2, L] all of whose prime factors lie in R_i, and let m_i(L) be the least number of integers coprime to Q_i among L consecutive integers.

*Counting fact C.* s_i(L) ≤ m_i(L) for 0 ≤ i ≤ 4 and every L ≥ 1.

*Proof of C.* m_i is non-decreasing in L, and m_i(L) = φ(Q_i)⌊L/Q_i⌋ + m_i(L mod Q_i), because L consecutive integers split into ⌊L/Q_i⌋ full periods and a run of length L mod Q_i. s_i is constant between consecutive R_i-smooth numbers. So it suffices to check the inequality at each R_i-smooth L. For L ≤ 2³² this is a finite computation (`smooth_lemma.py`; 17,194 values of L at level 0, and 2,182, 350, 63, 9 at levels 1 to 4). For L ≥ 2³², with t = ⌊log₂ L⌋ ≥ 32: s_i(L) ≤ ∏_p (1 + ⌊log_p L⌋) ≤ (1 + t)⁵ ≤ 2^t / 5 ≤ L/5, since 33⁵ < 2³²/5 and ((t+2)/(t+1))⁵ < 2; and m_i(L) ≥ φ(Q_i)(L/Q_i − 1) ≥ (8/35)L − 48 ≥ L/5. ∎

*Proof of Lemma Sm.* For 0 ≤ i ≤ 5 let S_i be the statement: for every finite set X of integers ≥ 2 with all prime factors in R_i, and every set W of consecutive positive integers with |W| ≥ max X, there is an injection μ : X → W with k ~ μ(k) and gcd(μ(k), Q_i) = 1 for all k ∈ X. Then S₀ is the lemma, and S₅ is trivial because X is empty. The proof is a double induction: downward on i, and for fixed i a strong induction on max X, over all windows W at once. So when proving S_i for a set X we may use S_{i+1} in full, and S_i for every set with a smaller maximum. The case X = ∅ is trivial. Let p = p_{i+1} and partition X into

* X₁ = {k ∈ X : p | k, k ≠ p},
* X₂ = {k ∈ X : p ∤ k, k composite},
* X₃ = the primes in X.

*X₁.* The set X₁/p = {k/p : k ∈ X₁} consists of integers ≥ 2 with prime factors in R_i, and its maximum is at most (max X)/p < max X. The set W/p = {j : pj ∈ W} is a set of consecutive positive integers with at least ⌊|W|/p⌋ ≥ ⌊(max X)/p⌋ ≥ max(X₁/p) elements. By induction there is an injection ν : X₁/p → W/p with k/p ~ ν(k/p) and ν(k/p) coprime to Q_i. Put μ(k) = p·ν(k/p). Then gcd(k, μ(k)) = p·gcd(k/p, ν(k/p)), so k/gcd(k, μ(k)) = (k/p)/gcd(k/p, ν(k/p)) is 1 or a prime; μ(k) is coprime to Q_i and divisible by p.

*X₂.* Its elements have all prime factors in R_{i+1}, so S_{i+1} gives an injection into elements of W coprime to Q_{i+1} = Q_i p. These are coprime to Q_i and not divisible by p, so they are distinct from the values used for X₁.

*X₃.* A prime is adjacent to every element of W. All values used so far are distinct elements of W coprime to Q_i, and by fact C

 |X| ≤ s_i(max X) ≤ m_i(max X) ≤ m_i(|W|) ≤ #{b ∈ W : gcd(b, Q_i) = 1}.

So at least |X₃| elements of W coprime to Q_i are still unused, and the primes take those. ∎

In words: write the prime factors of k in increasing order with multiplicity, k = r₁ r₂ ⋯ r_t. Then k is sent to a multiple of r₁ ⋯ r_{t−1} = k/P⁺(k) which, at every prime below r_{t−1}, has exactly the same valuation as k. Elements that are separated at some level of the induction can never collide, and within one level the count of candidates always beats the count of elements.

**Lemma Sm⁺.** In Lemma Sm the injection can be chosen so that, in addition, μ(k) is a multiple of k/P⁺(k) for every k ∈ X.

*Proof.* This does not follow from the statement of Lemma Sm, only from its proof: add "and μ(k) is a multiple of k/P⁺(k)" to each statement S_i and run the same induction. For k ∈ X₁, μ(k) = p·ν(k/p) and ν(k/p) is a multiple of (k/p)/P⁺(k/p); k/p ≥ 2 has all its prime factors at least p, so P⁺(k/p) = P⁺(k). For k ∈ X₂ it holds by S_{i+1}. For a prime k, k/P⁺(k) = 1. ∎

## Part C. The claim under review (Section 7.5 of the source)

**Theorem S″.** For every set A of n ≤ 24 integers ≥ 2 and every x ≥ 0, Γ(A, I) has a matching saturating A. Hence g(n) ≤ 2n for every n ≤ 24.

The argument does not use Section 7.3; it uses Lemma Sm, a version of it for 13-smooth sets that holds unless one explicit configuration occurs (Lemma Sm′), and the fact that two different progressions of at least 13 window elements cannot both fit into 23 elements (Lemma P). Recall that a *facet* of k is k/p for a prime p | k, and that for composite k, k ~ b if and only if some facet of k divides b.

#### Notation for the six primes

p₁, …, p₆ = 2, 3, 5, 7, 11, 13. For 0 ≤ i ≤ 6 put Q_i = p₁ ⋯ p_i and R_i = {p_{i+1}, …, p₆}. s_i(L) is the number of integers in [2, L] all of whose prime factors lie in R_i, and m_i(L) is the least number of integers coprime to Q_i among L consecutive integers.

**Counting fact C′.** s_i(L) ≤ m_i(L) for 0 ≤ i ≤ 5 and all L ≥ 1, except for (i, L) = (3, 13), (4, 13), (5, 13). There s_i(13) = 3, 2, 1 and m_i(13) = 2, 1, 0.

*Proof.* As for fact C in Section 7.1: m_i is non-decreasing and periodic-additive, s_i is constant between consecutive R_i-smooth numbers, so it suffices to check smooth L, and after a failing L to check the following integers one by one until the inequality holds again. For L ≤ 2⁴⁰ this is a finite computation (`ext23_checks.py`, part 1: 116,856 smooth values at level 0; the only failures are the three listed, and at L = 14 the inequality holds again at each of those levels). For L ≥ 2⁴⁰ with t = ⌊log₂ L⌋ ≥ 40: s_i(L) ≤ (1 + t)⁶ ≤ 2^t/5 ≤ L/5, since 41⁶ < 2⁴⁰/5 and ((t+2)/(t+1))⁶ < 2; and m_i(L) ≥ φ(Q_i)(L/Q_i − 1) ≥ (16/77)L − 480 ≥ L/5 because L ≥ 61,600. ∎

#### Lemma Sm′ (13-smooth sets, conditional)

Let X be a finite set of 13-smooth integers ≥ 2 and W a set of consecutive positive integers with |W| ≥ max X. Call an integer c ≥ 2 *critical* if 13c ∈ X, exactly 13 elements of W are multiples of c, and r = P⁺(c) is 7, 11 or 13. Suppose that for every critical c

 #{q prime : r ≤ q ≤ 13, qc ∈ X} ≤ #{j : cj ∈ W, j has no prime factor below r}.  (†)

Then there is an injection μ : X → W with k ~ μ(k) and (k/P⁺(k)) | μ(k) for every k ∈ X.

In particular the conclusion holds whenever there is no critical c.

*Proof.* For 0 ≤ i ≤ 6 let S_i′ be the statement: for every finite set X of integers ≥ 2 with all prime factors in R_i and every set W of consecutive positive integers with |W| ≥ max X that satisfy (H_i) below, there is an injection μ : X → W with k ~ μ(k), gcd(μ(k), Q_i) = 1 and (k/P⁺(k)) | μ(k).

(H_i): for every integer c ≥ 1 such that 13c ∈ X and exactly 13 elements of W are multiples of c, define ℓ = i if c = 1, and otherwise by p_{ℓ+1} = P⁺(c). Then

 #{q prime : p_{ℓ+1} ≤ q ≤ 13, qc ∈ X} ≤ #{j : cj ∈ W, gcd(j, Q_ℓ) = 1}.

When ℓ ≤ 2 this inequality is automatic: the left side is at most the number of primes in [p_{ℓ+1}, 13], which is 6, 5, 4 for ℓ = 0, 1, 2, and the right side counts integers coprime to Q_ℓ among 13 consecutive integers j, which is at least m_ℓ(13) = 13, 6, 4. So for i = 0, (H₀) is equivalent to requiring (†) for every critical c (the cases c = 1 and P⁺(c) ≤ 5 are automatic), and S₀′ is the lemma. S₆′ is trivial (X = ∅).

We prove S_i′ from S_{i+1}′ by strong induction on max X (all windows at once). Let p = p_{i+1} and partition X into X₁ = {k : p | k, k ≠ p}, X₂ = {k : p ∤ k, k composite}, X₃ = the primes in X.

*X₁.* X₁/p has prime factors in R_i and smaller maximum; W/p = {j : pj ∈ W} is a set of consecutive positive integers with at least ⌊|W|/p⌋ ≥ max(X₁/p) elements. (H_i) holds for (X₁/p, W/p): if c′ ≥ 1, 13c′ ∈ X₁/p and exactly 13 elements of W/p are multiples of c′, put c = pc′. Then 13c ∈ X, exactly 13 elements of W are multiples of c, and the index ℓ is the same for c′ (in the instance X₁/p, W/p) and for c (in X, W): if c′ = 1 both are i, and if c′ ≥ 2 all prime factors of c′ are ≥ p so P⁺(pc′) = P⁺(c′). The left side for c′ is at most the left side for c (as X₁ ⊆ X), and the right sides are equal (j ↦ j). So the induction hypothesis gives ν on X₁/p; put μ(k) = p·ν(k/p). Then k ~ μ(k), μ(k) is coprime to Q_i and divisible by p, and since P⁺(k/p) = P⁺(k), μ(k) is a multiple of k/P⁺(k).

*X₂.* Its elements have prime factors in R_{i+1}. (H_{i+1}) holds for (X₂, W): the case c = 1 does not occur because 13 ∉ X₂; for c ≥ 2 with 13c ∈ X₂ the index ℓ is the same as for (X, W), the left side only decreases and the right side is the same. S_{i+1}′ gives an injection of X₂ into elements of W coprime to Q_i p; these are not divisible by p, so they differ from the values used for X₁.

*X₃.* Primes are adjacent to everything and k/P⁺(k) = 1, so it suffices that |X| ≤ #{b ∈ W : gcd(b, Q_i) = 1}.
If |W| ≠ 13 or i ≤ 2: |X| ≤ s_i(|W|) ≤ m_i(|W|) by C′.
If |W| = 13 and i ∈ {3, 4, 5}: all elements of X are ≤ 13 with prime factors ≥ 7, so X ⊆ {7, 11, 13} consists of primes ≥ p_{i+1}. If 13 ∉ X then |X| ≤ s_i(13) − 1 = m_i(13). If 13 ∈ X, apply (H_i) with c = 1 (so ℓ = i): |X| ≤ #{j ∈ W : gcd(j, Q_i) = 1}. ∎

#### Lemma P (two long progressions)

If d ≠ d′ and both 𝒜(d) and 𝒜(d′) have at least 13 elements, then |𝒜(d) ∪ 𝒜(d′)| ≥ 24.

*Proof.* Let d < d′, N = |𝒜(d)|, and lcm(d, d′) = ud = vd′ with u > v ≥ 1. The common elements are the multiples of ud, i.e. every u-th element of 𝒜(d), so there are at most ⌈N/u⌉ of them, and the union has at least 13 + g(N) elements, where g(N) = N − ⌈N/u⌉ is non-decreasing in N. Thirteen multiples of d′ lie in I, so 12d′ < M, hence M/d > 12u/v and N ≥ ⌊M/d⌋ ≥ ⌊12u/v⌋; also N ≥ 13.

* u = 2: v = 1, N ≥ 24, g ≥ 12.
* u = 3: v ≤ 2, N ≥ 18, g ≥ 12.
* u = 4: v ≤ 3, N ≥ 16, g ≥ 12.
* u = 5: v ≤ 4, N ≥ 15, g ≥ 12.
* u = 6: v ≤ 5, N ≥ 14, g ≥ 11.
* u ≥ 7: N ≥ 13, g ≥ 13 − ⌈13/7⌉ = 11.

So the union has at least 24 elements. ∎

#### Two counts of odd numbers

(O1) Among 17 consecutive odd integers at least 7 are divisible by 3 or 5.
(O2) Among 19 consecutive odd integers at least 5 are divisible by 5 or 7.

*Proof.* Number the integers 0, 1, 2, …. The multiples of an odd integer m occupy one residue class of indices modulo m.
(O1) Indices 0..16. A class mod 3 has ≥ 5 indices, a class mod 5 has ≥ 3, a class mod 15 has ≤ 2. If the class mod 15 has ≤ 1 index the count is ≥ 5 + 3 − 1 = 7. If it has 2 (indices i, i + 15) then the class mod 3 has 6 indices and the class mod 5 has 4, and the count is 6 + 4 − 2 = 8.
(O2) Indices 0..18. A class mod 5 has ≥ 3 indices, with exactly 3 only for {4, 9, 14}; a class mod 7 has ≥ 2, with exactly 2 only for {5, 12} or {6, 13}; a class mod 35 has ≤ 1. If one of the two classes is larger than its minimum the count is ≥ 4 + 2 − 1 = 5 or 3 + 3 − 1 = 5. Otherwise the two classes are disjoint and the count is 3 + 2 = 5. ∎

#### Theorem S″

For every set A of n ≤ 24 integers ≥ 2 and every x ≥ 0, Γ(A, I) has a matching saturating A. Hence g(n) ≤ 2n for every n ≤ 24.

*Proof.* Suppose not. By Hall's theorem there is X ⊆ A with H = N(X) and h = |H| < |X| ≤ 24, so h ≤ 23. Only h ≤ 23 and |X| ≥ h + 1 are used.

**Step 0 (no primes).** A prime in X is adjacent to all of I, so h = M; but X ⊆ {2, …, M} gives |X| ≤ M − 1 < h.

**Step 1 (facets).** For k ∈ X and a prime p | k, 𝒜(k/p) ⊆ H and it has at least p elements. So p ≤ 23.

**Step 2 (primes ≥ 13).** Call a prime *big* if it is ≥ 13. By Lemma P and h ≤ 23 there is at most one integer d with 𝒜(d) ⊆ H and |𝒜(d)| ≥ 13. If no element of X has a big prime factor, X is 11-smooth and Lemma Sm (with W = I) gives an injection of X into N(X), contradicting |N(X)| < |X|. Otherwise let δ be that unique integer. For every k ∈ X and every big prime p | k, 𝒜(k/p) ⊆ H has at least p ≥ 13 elements, so k/p = δ. Consequently:

(a) every k ∈ X has at most one big prime among its prime factors, and if it has one, p, then k = pδ;
(b) with S = {p big prime : pδ ∈ X}, the elements of X having a big prime factor are exactly the pδ, p ∈ S; all other elements of X are 11-smooth;
(c) if a big prime r divides δ, then S = {r} (for p ∈ S, both p and r divide pδ, so p = r by (a)), and δ = D·r^g with g ≥ 1 and D 11-smooth.

Put L = 𝒜(δ), N = |L|, E = H ∖ L, ε = |E| = h − N, and J = {j : δj ∈ I}, a set of N consecutive integers. Let q* = max S. Then N ≥ q* ≥ 13 and q*δ ≤ M < (N + 1)δ. Elements of H that are not multiples of δ lie in E.

**Step 3 (rigidity: N ≤ h − 1).** Suppose N = h, so H = L. For k ∈ X and a prime p | k, 𝒜(k/p) contains two consecutive multiples of k/p, both multiples of δ, so δ | k/p. Hence k = δm with 2 ≤ m ≤ M/δ < N + 1, so X ⊆ {2δ, …, Nδ} and |X| ≤ N − 1 < h. Contradiction. So N ≤ h − 1 ≤ 22; in particular 23 ∉ S, i.e. S ⊆ {13, 17, 19}, M < 23δ, and ε ≥ 1.

**Step 4 (Case A: a big prime r divides δ).** By (c), S = {r}, k₀ = rδ is the only element of X with a big prime factor, δ = D r^g, and Y = X ∖ {k₀} is 11-smooth with |Y| ≥ h. Here ε ≤ 23 − 13 = 10.

Let y ∈ Y, p a prime dividing y, d = y/p. Since r ∤ d, an element td of 𝒜(d) lies in L only if r | t. If 𝒜(d) contained two elements of L, take two with no element of L between them: their values of t differ by a multiple of r, so at least r − 1 ≥ 12 elements of 𝒜(d) lie strictly between them, and these lie in H ∖ L = E, while ε ≤ 10. So |𝒜(d) ∩ L| ≤ 1 and |𝒜(d)| ≤ ε + 1 ≤ 11. Hence ⌊M/d⌋ ≤ 11 and d > M/12.

J has at least 13 elements, and any 10 consecutive integers contain one coprime to 210; fix j₀ ∈ J coprime to 210 and f₀ = δj₀ ∈ L.

*Claim.* If y ∈ Y is adjacent to f₀ then 11 | y, ε = 10 and 𝒜(y/11) ⊇ E.
Indeed some facet d of y divides f₀ = D r^g j₀, and r ∤ d, so d | D j₀. Put t = d / gcd(d, D); then t | j₀. All prime factors of t are ≤ 11 and j₀ is coprime to 210, so t is a power of 11. If t = 1 then d | D, so d ≤ D = δ/r^g ≤ δ/13 ≤ M/169, contradicting d > M/12. So 11 | d | y. Then |𝒜(y/11)| ≥ 11, so |𝒜(y/11)| = 11 = ε + 1, ε = 10, and the ten elements of 𝒜(y/11) outside L are all of E.

*If ε ≤ 9.* No element of Y is adjacent to f₀, so N(Y) ⊆ H ∖ {f₀}. Lemma Sm gives an injection of Y into N(Y), so |Y| ≤ h − 1, contradicting |Y| ≥ h.

*If ε = 10* (so N = 13 and h = 23). Let Y₁₁ be the set of y ∈ Y adjacent to f₀. For y ∈ Y₁₁, E consists of ten of the eleven terms of the progression 𝒜(y/11); ten of eleven consecutive terms always include two neighbouring terms, so y/11 is the smallest gap between two elements of E. Hence |Y₁₁| ≤ 1. Lemma Sm applied to Y ∖ Y₁₁ gives |Y| − 1 ≤ h − 1. If Y₁₁ = ∅ this is |Y| ≤ h − 1, a contradiction. So Y₁₁ = {y₁}; put d₁ = y₁/11. Then E ⊂ d₁ℤ, |𝒜(d₁)| = 11, so M < 12d₁, and 11d₁ ≤ M. Now count Y. For y ∈ Y let p = P⁺(y) and d = y/p; recall |𝒜(d)| ≤ 11, |𝒜(d) ∩ L| ≤ 1 and d > M/12.

* p = 2: y is a power of 2 with y = 2d > M/6. At most 3 powers of 2 lie in (M/6, M].
* p ≥ 3: 𝒜(d) has at least 3 elements; among three consecutive ones at most one is in L, so two are in E ⊂ d₁ℤ, at distance d or 2d. Hence 2d = a d₁ with an integer a. From d ≤ M/3 < 4d₁ we get a ≤ 7, and from d > M/12 ≥ 11d₁/12 we get a ≥ 2.
 – a odd, a ∈ {3, 5, 7}: an element t·d = t a d₁/2 lies in d₁ℤ only for even t; for odd t it is not in E, hence in L. So at most one t is odd, |𝒜(d)| ≤ 3, p = 3 and y = 3d: at most 3 elements.
 – a even, d = b d₁ with b ∈ {1, 2, 3}: y = p b d₁ ≤ M < 12 d₁ gives pb ≤ 11. For b = 1: p ∈ {3, 5, 7, 11}; b = 2: p ∈ {3, 5}; b = 3: p = 3. At most 7 elements.

So |Y| ≤ 3 + 3 + 7 = 13 < 23 ≤ |Y|. Contradiction.

**From now on δ is 11-smooth (Case B).**

**Step 5 (17 or 19 in S).** Suppose S′ = S ∩ {17, 19} ≠ ∅ and let q* = max S′, so N ≥ q* and ε ≤ 23 − q*: ε ≤ 6 if q* = 17 and ε ≤ 4 if q* = 19.

*(5a) Primes of δ.* Let p | δ. 𝒜(q*δ/p) ⊆ H has at least ⌊pM/(q*δ)⌋ ≥ p elements t·(q*δ/p), and such an element lies in L iff p | t. So p − 1 of any p consecutive ones lie in E, and p ≤ ε + 1.

*(5b) Proxies.* Recall δ ≥ 2 (Step 0), so P⁺(δ) is defined. Let Π′ be the set of primes p̃ with P⁺(δ) ≤ p̃ ≤ 13 and T′ = {p̃ ∈ Π′ : p̃δ ∈ X}. Then |Π′ ∖ T′| ≤ |S′| − 1.
Suppose not, and choose P* ⊆ Π′ ∖ T′ with |P*| = |S′|. Let X* = (X ∖ {qδ : q ∈ S′}) ∪ {p̃δ : p̃ ∈ P*}. By (b) and S ⊆ {13, 17, 19} (Step 3), X* is 13-smooth; its elements are ≤ M; the p̃δ are new, distinct elements. There is no critical c for (X*, I): if 13c ∈ X* then either 13c ∈ X, so c = δ by Step 2, or 13c = p̃δ with δ 11-smooth, so p̃ = 13 and again c = δ; and δ has N ≥ 17 multiples in I, not 13. So Lemma Sm′ applies and gives an injection μ of X* into I with k ~ μ(k) and (k/P⁺(k)) | μ(k). For p̃ ∈ P*, P⁺(p̃δ) = p̃, so μ(p̃δ) is a multiple of δ, i.e. μ(p̃δ) ∈ L, and every element of L is adjacent to every qδ. Replacing the |S′| proxies by the |S′| elements qδ, q ∈ S′, on the same hosts gives an injection of X into N(X). Contradiction.

*(5c) Facets of the p̃δ.* Let p̃ ∈ T′ and let p ≠ p̃ be a prime dividing δ. Then 𝒜(p̃δ/p) ⊆ H has at least n = ⌊pq*/p̃⌋ elements t·(p̃δ/p) with consecutive t, and such an element lies in L iff p | t. So at least e(p, p̃) = n − ⌈n/p⌉ of them lie in E, and e(p, p̃) ≤ ε.

*q* = 17.* Then S′ = {17}, so T′ = Π′ by (5b), and ε ≤ 6, so the primes of δ are ≤ 7 by (5a).
 – If 7 | δ: 11 ∈ Π′ = T′ but e(7, 11) = 10 − 2 = 8 > 6.
 – Else if 5 | δ: 7 ∈ T′ but e(5, 7) = 12 − 3 = 9 > 6.
 – Else if 3 | δ: 5, 7 ∈ T′. e(3, 5) = 10 − 4 = 6, so ε = 6 and E is exactly the set S₅ of elements of 𝒜(5δ/3) outside L. The set S₇ of elements of 𝒜(7δ/3) outside L has at least e(3, 7) = 7 − 3 = 4 elements, all in E = S₅, so all multiples of 35δ/3. Four multiples of 35δ/3 span 35δ > M.
 – Else δ = 2^a with a ≥ 1: 3, 5 ∈ T′. I contains t·δ/2 for at least 34 consecutive t, hence for 17 consecutive odd t. For odd t the element is not in L; if 3 | t it lies in 𝒜(3δ/2) ⊆ H and if 5 | t in 𝒜(5δ/2) ⊆ H, so in E. By (O1), ε ≥ 7 > 6.

*q* = 19.* Then ε ≤ 4 and the primes of δ are ≤ 5.
 – If 5 | δ: Π′ = {5, 7, 11, 13} and e(5, 7) = 13 − 3 = 10, e(5, 11) = 8 − 2 = 6, e(5, 13) = 7 − 2 = 5, all > 4. So |Π′ ∖ T′| ≥ 3 > |S′| − 1.
 – Else if 3 | δ: 5, 7 ∈ Π′ and e(3, 5) = 11 − 4 = 7, e(3, 7) = 8 − 3 = 5, both > 4. So |Π′ ∖ T′| ≥ 2 > |S′| − 1.
 – Else δ = 2^a: e(2, 3) = 12 − 6 = 6 > 4, so 3 ∉ T′. By (5b), |S′| = 2 and T′ = Π′ ∖ {3} ∋ 5, 7. I contains t·δ/2 for at least 38 consecutive t, hence for 19 consecutive odd t, and as before those with 5 | t or 7 | t lie in E. By (O2), ε ≥ 5 > 4.

Each case is a contradiction, so S′ = ∅.

**Step 6 (S = {13}).** Now k₀ = 13δ is the only element of X with a big prime factor, so X is 13-smooth and 13δ is its only multiple of 13. Apply Lemma Sm′ to X and W = I. If (†) holds for every critical c, we get an injection of X into N(X), a contradiction. So some critical c violates (†). Since 13c ∈ X, c = δ. So N = 13, M < 14δ, and r = P⁺(δ) ∈ {7, 11} (r = 13 is excluded because δ is 11-smooth in Case B).

*r = 7.* The right side of (†) is at least m₃(13) = 2, so the left side is 3: 7δ, 11δ, 13δ ∈ X. 𝒜(11δ/7) ⊆ H has at least ⌊7M/(11δ)⌋ ≥ 8 elements t·(11δ/7), in L iff 7 | t; so at least 6 lie in E. 𝒜(13δ/7) ⊆ H has at least 7 elements, at least 6 in E. A common element is a multiple of 143δ/7 > 20δ > M, so there is at most one. Hence ε ≥ 11 and h ≥ 24. Contradiction.

*r = 11.* The right side of (†) is at least m₄(13) = 1, so 11δ, 13δ ∈ X. 𝒜(13δ/11) ⊆ H has at least ⌊11M/(13δ)⌋ ≥ 11 elements t·(13δ/11), in L iff 11 | t; so at least 10 lie in E, ε ≥ 10 and h ≥ 23. So h = 23, ε = 10, and E is exactly the set of elements of 𝒜(13δ/11) outside L.

Put u = δ/11. Then L consists of multiples of 11u and E of multiples of 13u, so H ⊂ uℤ and b/u is divisible by 11 or 13 for every b ∈ H. For k ∈ X and a prime p | k, 𝒜(k/p) contains two consecutive multiples of k/p, both in uℤ, so u | k/p. Write k = um; then 2 ≤ m ≤ M/u < 154. For a prime p | m put d′ = m/p; the elements of 𝒜(k/p) are t d′ u for at least p consecutive values of t, and each t d′ is divisible by 11 or 13.

(∗) If gcd(d′, 143) = 1 then each such t is divisible by 11 or 13. Among three consecutive integers at most one is divisible by 11 and at most one by 13. So there are at most two values of t, hence p = 2 and |𝒜(k/2)| = 2.

 – If 11 | m: take p = 11. There are at least 11 values of t, so by (∗) d′ = m/11 is divisible by 11 or 13, i.e. 121 | m or 143 | m; as m < 154, m ∈ {121, 143}.
 – If 13 | m and 11 ∤ m: take p = 13. By (∗), 13 | m/13, so 169 | m, impossible.
 – If gcd(m, 143) = 1: by (∗) every prime factor of m is 2, so m = 2^a, and |𝒜(2^(a−1) u)| = 2 gives ⌊M/(2^(a−1) u)⌋ ≤ 2, so 2^(a−1) > M/(3u) ≥ 143/3, 2^(a−1) ≥ 64 and m ≥ 128; as m < 154, m = 128.

So X ⊆ {121u, 128u, 143u} and |X| ≤ 3 < 24. Contradiction.

All cases lead to a contradiction, which proves the theorem. ∎
