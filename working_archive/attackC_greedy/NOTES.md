# Attack C: an explicit greedy matching for Statement (M)

*12 November 2026. Folder `attackC_greedy/`. Nothing here is refereed. **(M) is not proved.** The lemmas of Section 2 are proved in full below (checked step by step by hand; the computational facts they are combined with are marked as such). Sections 3 to 5 are computation; every counterexample listed there was re-checked on actual integers (Section 3, "Checks on integers").*

## 0. Summary

* **Rules that may give an exact host away fail, at small sizes.** Serve the classes from the largest m down. A rule that does not first give each class its *exact hosts* (window elements b whose class divisors all divide m) can be starved. Smallest failure found: **p = 17, L = 650, x = 2972658** (J = {x+1, …, x+L}), rule "most later demand first": class 6 finds 21 free multiples of 6 for its 22 sources, while all 457 sources can be matched. Taking types in random order fails even at **p = 7** (L = 3000), where (M) is a theorem. The earlier tests (`hinge23.py`, `hinge24.py`: adversarial choices for L ≤ 500) had found no failure.
* **Exact-first is free** (Lemma 2.3, proved): exact hosts can only be used by divisors of m, so giving them to m first never hurts, and (M) is equivalent to placing only the *deficits* d_m = (c_m − N_m)⁺ on spare hosts.
* **Exact-first alone is not enough.** An exact-first rule that spends its remaining choices on the multiples of one class fails at **p = 31, L = 30,000, x = 40322013063519293270256116**: class 60 finds 74 free multiples of 60 for 85 sources, while all 27,165 sources can be matched (explicit injection checked on integers). So the two "counting" conditions that would make every exact-first greedy succeed, (CB) and (RCB), are false (explicit windows in Section 4).
* **Good exact-first rules never failed**: "small" (smallest smooth part first), "fewfut" (fewest later classes first), "futdem", "maxfut", "prot", "pressure", "minfut". No failure at any of the **277,720 window positions with 10 ≤ L ≤ 140** (every prime 5 ≤ p ≤ L/2), nor in any hill-climb (p ≤ 41, L ≤ 50,000). They are far from failing: the worst class loses at most **0.25** of its allowance to intruders (fewfut; small 0.18, pressure 0.21), against 0.95 to 1.05 for the exact-first adversaries.
* **Tree (laminar) greedies are exactly the orders of Proposition 9.23** (Theorem 2.7, proved): the tree greedy of an order succeeds iff all its blocks are ≥ 0. This gives an explicit greedy for every p ≤ 17 (Corollary 2.8, with the status of Theorems H and H′). For p = 19 every fixed order fails on an explicit window. **New: for p = 23 and p = 29 there are windows in which every order fails, even an order chosen after seeing the window** (L = 6,000 resp. 2,000 and 3,000; checked on integers). For p = 19 no such window was found (L ≤ 20,000).
* **The good rules' success uses the arithmetic of windows**: with arbitrary supplies on the same class/type lattice (Hall's condition kept), every rule tested fails (p = 13, L = 300). So their success does not follow from Hall's condition alone; a proof has to use the arithmetic of windows.
* **Candidates that survived**: the licence statement **(EXc)** (it implies (M); held everywhere, Hall ratio on principal up-sets ≤ 0.39) and the time-graded charging invariant **INV-G** for the good rules (ratio ≤ 0.19 on the hardest windows). Neither is proved.
* **Where it stops.** A proof by greedy may (i) take exact hosts first (Lemma 2.3), but must (ii) choose the deficit hosts by a specific rule (counting does not suffice), and (iii) bound the deficits of the intruders (m/v)·u that land in the multiples of m·u through the correlation between the windows J/((m/v)u) and J/m. I found no such bound.

## 1. Setting, and the reduction used by all scripts

p prime, L ≥ 1, J = {x+1, …, x+L}. Φ_p(y) = #{p-rough t ≤ y} (1 counted), Ψ_p(y) = #{p-smooth n ≤ y} (1 counted). The **classes** are the p-smooth m with c_m := Φ_p(⌊L/m⌋) − 1 ≥ 1; this holds iff ⌊L/m⌋ ≥ p iff m ≤ L/p (if ⌊L/m⌋ ≥ p then p is counted; otherwise only t = 1 is rough). ℓ_m = ⌊L/m⌋, μ_J(m) = #{b ∈ J : m | b} = ℓ_m + ε_m with ε_m ∈ {0, 1}. A *greedy* serves the classes in decreasing order of m; class m takes c_m free multiples of m, chosen by a *rule*; it fails at m if fewer than c_m are free.

**Lemma 1.1 (capped types).** Let R be the primes r < p with r ≤ L/p, a_r = max{a : r^a ≤ L/p}, and τ(b) = ∏_{r ∈ R} r^{min(v_r(b), a_r)} (the *capped type* of b). For every class m: m | b ⟺ m | τ(b); and τ(b) is the lcm of the classes dividing b. Hence which classes may use b depends only on τ(b), and the whole problem depends on x only modulo P(L, p) = ∏_{r ∈ R} r^{a_r}.

*Proof.* A class m has v_r(m) ≤ a_r for r ∈ R and no other prime factor, so m | b ⟺ v_r(m) ≤ v_r(b) for all r ∈ R ⟺ v_r(m) ≤ min(v_r(b), a_r) for all r ∈ R ⟺ m | τ(b). Each r^e with e ≤ min(v_r(b), a_r) is a class dividing b, so τ(b) divides the lcm of the classes dividing b; conversely each such class divides τ(b). Every class divides P(L, p), so m | b depends only on b mod P(L, p). ∎

P(L, p) is much smaller than the period ∏ r^e (r^e > L) of `hinge19.py` and `hinge23.py`; for (p, L) = (11, 93) it is 840. Hosts of the same capped type are interchangeable for every class, so `gm.py` works with types and supplies N_t = #{b ∈ J : τ(b) = t}, and the exact optimum is a maximum flow classes → types (checked against a direct matching on integers in 300 instances, `test_gm.py`).

## 2. What is proved

**Lemma 2.1 (demand of a principal up-set).** For every class m, Σ_{k p-smooth, mk a class} c_{mk} = ℓ_m − Ψ_p(ℓ_m).

*Proof.* Every t ≤ ℓ_m is uniquely k·t′ with k p-smooth and t′ p-rough. If t′ > 1 (t not p-smooth; there are ℓ_m − Ψ_p(ℓ_m) such t) then m t ≤ L is a source with p-smooth part m k, and m k ≤ L/t′ ≤ L/p, so m k is a class. Conversely every source of a class m k is m·(k t′) with k t′ ≤ ℓ_m not p-smooth. ∎

**Proposition 2.2 (margin identity).** In any greedy, when class m is reached with all larger classes served, let X_m be the number of multiples of m in J taken by classes M > m with m ∤ M (the *intruders* of m). Then

  (free multiples of m) − c_m = Ψ_p(ℓ_m) + ε_m − X_m.

So the greedy serves m iff X_m ≤ A(m) := Ψ_p(ℓ_m) + ε_m (the *allowance* of m).

*Proof.* J has ℓ_m + ε_m multiples of m. The larger classes divisible by m are the classes m k with k > 1; all their hosts are multiples of m and, by Lemma 2.1, they took ℓ_m − Ψ_p(ℓ_m) − c_m of them. The intruders took X_m. The classes below m have not been served. ∎

The scripts report ρ = max_m X_m / A(m) for a run; the greedy fails iff ρ > 1.

**Lemma 2.3 (exact hosts; exact-first is safe).** Call b ∈ J an *exact host* of the class m if τ(b) = m, i.e. m | b and every class dividing b divides m. Let N_m be their number and d_m = (c_m − N_m)⁺ the *deficit* of m.
(a) Only divisors of m can use an exact host of m; in particular no class larger than m can.
(b) Let ψ assign every class m of a set 𝒦 of classes to c_m distinct hosts of a set B ⊆ J, and suppose B contains all exact hosts of the classes in 𝒦. Then there is such an assignment into B in which every m ∈ 𝒦 uses min(N_m, c_m) exact hosts.
(c) Consequently: (M) holds for J iff the *deficit problem* (DP) is solvable: place d_m units of each class m on hosts of types t ≠ m with m | t, at most (N_t − c_t)⁺ per type t (c_t := 0 if t is not a class). Under an exact-first greedy (each class first takes all its exact hosts, up to c_m) a class with d_m = 0 is always served, and every intrusion is a non-exact host of the intruder.

*Proof.* (a) If M | b then M | τ(b) = m. (b) Suppose m ∈ 𝒦 uses fewer than min(N_m, c_m) exact hosts. Then some exact host h ∈ B of m is not used by m, and m uses some non-exact host b. If h is not used at all, give h to m instead of b. Otherwise h is used by a class m′ ∈ 𝒦, m′ ≠ m, and m′ | m by (a); give b to m′ (m′ | m | b) and h to m. This raises the number of exact hosts used by m and does not change the number of exact hosts used by any other class (b is not exact for m′: τ(b) ≠ m and m | τ(b), so τ(b) = m′ would force m | m′ < m). Repeat. (c) Apply (b), with B = J and 𝒦 = all classes, to an assignment witnessing (M): every class then uses min(N_m, c_m) exact hosts, and the d_m remaining sources of m use hosts of types t ≠ m in ↑m; of the N_t hosts of type t, class t (if it is a class) already uses min(N_t, c_t), so at most (N_t − c_t)⁺ are left. The converse is clear. In any greedy, when m is reached its exact hosts are all free (by (a), the only other classes that can use them are its proper divisors, not yet served), so a class with N_m ≥ c_m is served. A multiple b of m taken by an intruder M is not exact for M: m would be a class dividing b, so m | τ(b) = M. ∎

(Lemma 2.3 does **not** say that the remaining choices of an exact-first greedy are safe; Section 3 shows they are not.)

**Lemma 2.4 (where intruders land).** If M > m and m ∤ M, put g = gcd(m, M), v = m/g, u = M/g. Then v > 1, u > v, gcd(u, v) = 1, lcm(m, M) = m u, and M can take a multiple of m only among the multiples of m u. So the intruders of m are the classes (m/v)·u with v | m, v > 1, u > v coprime to v and m u/v ≤ L/p. (Immediate.)

**Proposition 2.5 (localised bound).** Run an exact-first greedy up to class m. Let Q be a set of intruders of m, H_Q the set of capped types divisible by m·u(M) for some M ∈ Q, and H any up-set of capped types with H_Q ⊆ H ⊆ ↑m ∖ {m}. Then

  X_m ≤ Σ_{M intruder of m, M ∉ Q} d_M + [N(H) − c(H)],  N(H) = Σ_{t ∈ H} N_t, c(H) = Σ_{t ∈ H, t a class} c_t.

*Proof.* The intruders in Q take multiples of m only with types in H_Q ⊆ H (Lemma 2.4). Every class t ∈ H is a multiple of m other than m, so it was served before m and took c_t hosts, all with types in ↑t ⊆ H. So the intruders in Q took at most N(H) − c(H) hosts with types in H. Every other intruder M took exactly d_M non-exact hosts, and by Lemma 2.3(c) its intrusions are among them. ∎

**Corollary 2.6 (three sufficient conditions).**
(CB) If Σ_{M intruder of m} d_M ≤ A(m) for every class m, then every exact-first greedy succeeds (Proposition 2.5 with Q = ∅, and Proposition 2.2).
(RCB) Let F_m be the maximum flow from the intruders M of m (capacity d_M) to the types t ∈ ↑m ∖ {m} (capacity (N_t − c_t)⁺), with an edge M → t iff M | t. If F_m ≤ A(m) for every m, every exact-first greedy succeeds. *Proof:* when m is reached, every class t > m has taken min(N_t, c_t) hosts of its own type t, so the intrusions of an exact-first greedy form such a flow (each intruder sends at most d_M, Lemma 2.3(c)); hence X_m ≤ F_m.
(EXc) Call a capped value t ≤ L with N_t > c_t a *licence*. If the deficit units {(m, i) : 1 ≤ i ≤ d_m} can be sent injectively to licences t with m | t, then (M) holds for J. *Proof:* give every class m min(N_m, c_m) of its exact hosts and, for each deficit unit sent to t, one host of type t; type t then serves at most min(N_t, c_t) + 1 ≤ N_t hosts. ∎ (If a greedy places its deficits on distinct licences, then X_m ≤ #(licences in ↑m ∖ {m}) ≤ Ψ_p(ℓ_m) − 1 directly.)

(CB) and (RCB) are **false** in general (Section 4). (EXc) is unrefuted.

**Theorem 2.7 (tree greedies are orders).** Fix an order π of the primes below p. For a p-smooth n ≥ 2 let q(n) be the prime of n that comes last in π, S(n) the set of primes before q(n), and T(n) = {n s : s p-smooth, every prime of s is q(n) or after it in π}; T(1) = all p-smooth numbers. The *tree greedy* of π serves the classes from the largest down and gives class n only (any) free hosts b with m_p(b) ∈ T(n). It serves every class iff every block

  V(n) = #{j ∈ J/n : j free of S(n)} − #{t ≤ ⌊L/n⌋ : t free of S(n), t not p-smooth}   (n a class)

is ≥ 0; if some V(n) < 0, it fails at the largest such n.

*Proof.* (i) T(n) is the set of descendants of n in the tree with parent(k) = k/q(k): the children of k are k r with r = q(k) or after it in π, so the descendants of n are n r₁ ⋯ r_j with q(n) ≤ r₁ ≤ ⋯ ≤ r_j in π, i.e. n s with s as stated. Subtrees of a rooted tree are laminar: two of them are disjoint or nested. (ii) V(n) = #{b ∈ J : m_p(b) ∈ T(n)} − Σ_{t ∈ T(n), t class} c_t: an element b ∈ J with m_p(b) ∈ T(n) is b = n j with m_p(j) free of S(n), i.e. with j ∈ J/n free of S(n); a source with smooth part in T(n) is n t with t ≤ ⌊L/n⌋ not p-smooth and free of S(n), and Σ_{t ∈ T(n)} c_t counts exactly these sources. (iii) Suppose all classes above n were served. A served class t either lies in T(n), and then T(t) ⊆ T(n), or T(t) ∩ T(n) = ∅, because T(n) ⊆ T(t) would make n a descendant, hence a proper multiple, of t, so t < n. So the hosts with smooth part in T(n) taken so far are exactly Σ_{t ∈ T(n), t ≠ n} c_t, and n can be served iff V(n) ≥ 0. Induction over the classes in decreasing order gives both claims; V(1) = Ψ_p(L) ≥ 1. ∎

**Corollary 2.8.** (a) The tree greedy of the increasing order for p ≤ 11, and of the decreasing order for p = 13 and 17, always succeeds: its blocks are the brackets of Propositions 9.22 and 9.23, which are ≥ 0 by the computations behind Theorems H and H′ (J/n contains ⌊L/n⌋ consecutive integers). This is an explicit greedy matching for every p ≤ 17, with the status of Theorems H and H′ (not refereed). (b) For p = 19 every order fails: if r is the last prime of π, the block of the class n = r has S(n) = all other primes, and for each r < 19 there is a window with V(r) < 0 (`tree_fail19.log`). (c) For p = 23 and 29 there are windows in which every order fails (`check_noorder.log`): for every prime r < p some class n divisible by r has a negative block with S = all primes but r, and that is its block in every order whose last prime is r. *(b) and (c) are computations, checked on integers.*

## 3. Rules tried, and their failures (smallest cases first)

All rules serve the classes from the largest m down and order the candidate types. "ex…" = exact type first. ρ = max_m X_m/A(m) (> 1: failure). In every failure the exact optimum (max flow) served all sources.

| rule | takes first | smallest failure found: (p, L, x), stuck class: free multiples / sources | worst ρ where it did not fail |
|---|---|---|---|
| maxdem | types whose later users have the largest total demand | **(17, 650, 2972658), class 6: 21/22**; also (17, 700, 19549177): 23/24; (19, 1000); (23, 1000) | none found below L = 650 (L = 500 to 625, p = 13, 17: ρ ≤ 1.000) |
| manyfut | types usable by the most later classes | (19, 1300, 1503901657), class 6: 39/40; (23, 1300) | 1.000 at (19, 900) |
| advpress | types with the largest pressure of later classes | (23, 3000) and other (p, 3000) | – |
| random | types in random order (seeded) | **(7, 3000, 5570178), class 36: 21/22** (14 of 400 seeds fail) | – |
| large | largest smooth part | (31, 10000, 25401289326344620717), class 12: 130/135 | 0.997 at (37, 7000) |
| exint:n | exact first, then hosts in ↑n, then most later classes | **(31, 30000, 40322013063519293270256116), class 60: 74/85**; (37, 30000) | 0.987 at L = 25,000 |
| extarget / exdem / exmany | exact first, then: the later class with least residual slack / most demand / most classes | none | 0.95 / 0.95 / 0.81 (on the exint failure window) |
| exlarge / exrandom | exact first, then largest / random | none | 0.46 / 0.28 |
| small | smallest smooth part (exact first automatically) | none | 0.177 |
| fewfut | fewest later classes (ties: smaller part) | none | 0.254 |
| futdem | least later demand | none | 0.23 |
| maxfut | smallest largest later user | none | 0.191 |
| prot | protected hosts (Lemma 9.20) first, then fewfut | none | 0.18 |
| pressure | least Σ c_d / free(↑d) over later users d | none | 0.21 |
| minfut | fewest later classes (ties: larger part) | none | 0.18 |
| tree greedy, fixed order (Thm 2.7) | blocks T(n) only | p = 19, every order (windows with L = 323 to 355, `tree_fail19.log`) | succeeds for p ≤ 17 |
| tree greedy, order chosen per window | best order for the window | (29, 2000, 1804815909479), (29, 3000, 1402745429891), (23, 6000, 1982913194318180) | p = 19: none found, L ≤ 20,000 (the best order's worst block reached 0) |

*Every window position* (`exh.py`; L ≤ 140, all primes 5 ≤ p ≤ L/2, x over a full period P(L, p); 51,044 windows for L ≤ 100 and 226,676 for 101 ≤ L ≤ 140; all rules except pressure, advpress, extarget, exint): no failure of any rule (hence (M) held). Every failure found has L ≥ 650; between L = 141 and 649 only hill-climbing was done.

*How the failures were found.* `climb.py` hill-climbs the residues x mod r^{a_r} to maximise ρ (or another objective), from random, hostile (`gm.hostile_x`, residues chosen prime by prime to cover the window) and centred starts. Campaigns: `campaign1.log` (17 rules × p ∈ {7, 11, …, 41} × L ∈ {300, 1000, 3000, 10000}, 6 s each); `campaign_final3.log`, `campaign_final5.log`, `campaign_final6.log`, `campaign_final7.log` (dense L for the adversaries); `campaign_exint1.log`, `campaign_final1.log` (exint:30/42/60 at L = 10,000 to 30,000; the second stopped early, both partial); `campaign_final4.log` (good rules at L = 30,000 and 50,000; (EXc)); `campaign_rcb1.log`; `campaign_noorder.log`, `campaign_noorder2.log`.

*Checks on integers.* `certify.py` replays a recorded run on the actual integers of J: classes and demands recomputed from the sources u ≤ L, each host checked to be a multiple of its class, exact-first rules checked to have taken all their exact hosts first, and the free multiples of the stuck class counted on the integers; then it builds an explicit injection u ↦ φ(u) from the max flow and checks m_p(u) | φ(u), injectivity and φ(u) ∈ J. `verify.py` replays the rule host by host with its keys recomputed from b and finds a maximum matching sources ↔ J (networkx Hopcroft–Karp). Logs: `certify_maxdem_17_650.log` (21/22; matching 457/457), `certify_manyfut_19_1300.log` (39/40; 967/967), `certify_random_7_3000.log` (seed 6: 21/22; 2877/2877), `certify_large_31_10000.log` (130/135; 8419/8419), `certify_exint60_31_30000.log` (74/85; 27165/27165).

*Mechanism.* The starved class is always highly composite (6, 12, 36, 60; in near-failures also 30, 42, 120) and has a deficit of its own. Non-exact-first rules intrude although the intruder still has exact hosts: at (17, 650) under maxdem, class 9 (14 sources) takes 13 multiples of 18, class 15 takes 7 multiples of 30, class 16 takes 6, … (`analyze_maxdem650.log`); under small the intruders take 2 multiples of 6 in all. Exact-first adversaries intrude only with deficit hosts, but class 60 at L = 30,000 has many intruders (every v | 60 and every u ∈ (v, 500v/31] coprime to v): 125, 105, 140, 100, 96, 80, 75, 95, … take 9, 8, 7, 7, 7, 7, 7, 6, … multiples of 60, in total 266 > A(60) = 255 (`analyze_exint60.log`); under small the total is 31, under fewfut 0.

*Abstract instances (is good-rule success combinatorial?).* `abstract_climb.py` keeps the classes, demands and types of a real (p, L) but moves units of supply between types, keeping Hall's condition (max flow = demand) and the total L. Without further constraints fewfut, small, pressure and exdem all fail at (13, 300) (each climb stopped at its first failure, within its budget of 3,000 moves) (`abstract1.log` to `abstract4.log`). So these rules are **not** optimal for the abstract transport problem; their success on windows rests on the arithmetic of windows. With the additional constraint that every class has ℓ_m or ℓ_m + 1 hosts in its up-set (`counting`), no failure was found (`abstractc*.log`), but that local search moves very little and is inconclusive. Deleting hosts from real windows down to a tight instance (`tight_abstract.py`) makes every exact-first rule succeed and the non-exact-first ones fail; also uninformative about the choice among exact-first rules.

## 4. Invariants and sufficient conditions tried

| statement | status | evidence |
|---|---|---|
| (P): protected hosts alone suffice (note, Prop. 9.21) | false | p = 11, L = 93 (note) |
| principal residual slack free(↑d) − (demand of later classes in ↑d) ≥ 0 | equivalent to success (Prop. 2.2); it decreases by the intrusions and carries nothing else | – |
| (CB) Σ deficits of intruders ≤ A(m) | **false** | (13, 50000, 44730007660769294), class 1024: 69 > 33 (`fastcb.py`); every rule still succeeds there |
| (RCB) F_m ≤ A(m) | **false** | (23, 20000, 99549881253390372469), class 60: 168 > 167; (29, 20000, 6456654883975678730147), class 42: 242 > 230; on the exint failure window, class 42: 346 > 324 (`campaign_rcb1.log`, `rcb.py`) |
| every exact-first greedy succeeds | **false** | exint:60 at (31, 30000), Section 3 |
| Prop. 2.5 with Q = all intruders | false: it reduces to "the hosts of ↑m that no intruder can reach cover the demand of the classes there", a (P)-type statement | same mechanism as (P) |
| tree blocks V_π(n) ≥ 0, π fixed | true for p ≤ 17 (H, H′); false for p = 19, every π | `tree_fail19.log` |
| ∃ π depending on J with all blocks ≥ 0 | false for p = 23, 29; unrefuted for p = 19 | `check_noorder.log`, `adaptive1.log`, `campaign_noorder*.log` |
| (EXc) licence matching | **unrefuted** | random, hostile and climbed windows, p ≤ 41, L ≤ 50,000; Hall ratio on principal up-sets ≤ 0.393 (`campaign_final4.log`); holds in the exint failure window (501 deficit units, all placed) |
| INV-G (below) for small, fewfut, pressure, maxfut | **unrefuted** | worst A/G = 0.19 (fewfut, (13, 50000)); 0.16 on the exint failure window (`inv_graded.log`, `inv_graded_hard.log`); for the adversaries it fails exactly where they fail (1.05 exint:60, 1.03 maxdem) |
| (LIC-d): at most one intrusion into a given class at each type, all on types ≤ L (would give INV-G at once) | false | up to 7 intrusions into one class at one type (small, class 51, type 1020, exint window; `lic_d.log`); "small" did put every intrusion on a type ≤ L in these windows |

**INV-G (graded charging).** For classes d < M let A(d, M) be the number of multiples of d taken by intruders of d among the classes ≥ M, and G(d, M) = #{p-smooth s ∈ [M, L] : d | s}. INV-G: A(d, M) ≤ G(d, M) for all d < M. Taking M = the smallest class above d gives X_d ≤ Ψ_p(ℓ_d) − 1 < A(d), i.e. success, and the statement is a quantity carried from class to class (each intruder M may use up the smooth multiples of d that are ≥ M). It is not proved for any rule, and (LIC-d), the naive way of charging it, is false.

## 5. Where the attempt stops

1. **What a greedy proof must contain.** By Proposition 2.2 the greedy fails at m exactly when the intruders (m/v)·u take more than Ψ_p(ℓ_m) + ε_m multiples of m. By Lemma 2.3, under exact-first only deficit hosts intrude; by the failure at (31, 30000), the rule must choose those hosts well, and by the failures of (CB) and (RCB) no bound by counting deficits and spare hosts suffices. The abstract instances show that the good rules are not optimal combinatorially. So a proof needs a specific rule and an arithmetic bound on the deficits of the intruders of m that land in ↑(m u), using the correlation between the windows J/((m/v)u) and J/m. I did not find it.
2. **Laminar greedies cannot reach large p.** Theorem 2.7 identifies them with the orders of Proposition 9.23, and Corollary 2.8(c) shows that no order works, even per window, for p = 23 and 29. A greedy that proves (M) beyond p = 19 must let a class use hosts in overlapping (non-laminar) sets, as the good exact-first rules do.
3. **Why "small" is hard to break, and why that is not a proof.** Under "small" (types by increasing capped value), an intruder M of m takes a multiple of m only through a host M·σ with v | σ (Lemma 2.4, v = m/gcd(m, M)), so σ ≥ v ≥ the smallest prime of m, and only after all its free hosts with smaller cofactor value are gone. This protects m roughly as Lemma 9.20 does, but on the side of the intruders, and the worst classes for "small" are the even ones (v = 2, intruders (m/2)·u with u odd), which this does not control.
4. **The statements worth attacking next:** (EXc) (it implies (M); its Hall condition: for every up-set U of capped types, Σ_{m ∈ U} d_m ≤ #{licences in U}), and INV-G for the rule fewfut or small. Both held in every window tried, with a factor of about 2.5 to spare for (EXc) on principal up-sets and about 5 for INV-G.

## 6. Scripts and logs

All in `attackC_greedy/`. Python 3.14 with NumPy and networkx; at most 4 worker processes; no run longer than about 10 minutes.

| file | content |
|---|---|
| `gm.py` | classes, capped types (Lemma 1.1), the greedy with all rules (`RULES`, `exint:n`, `intrude:n`), Dinic max flow, window generators |
| `test_gm.py` | gm against a direct matching on integers (300 instances, no mismatch) |
| `climb.py` | hill-climbing over x mod r^{a_r}; objectives: any rule, `crude` (CB), `rcb`, `exc`, `noorder` |
| `campaign.py`, `campaign_obj.py`, `campaign_jobs.py` (+ `jobs_*.txt`) | parallel drivers (4 workers) |
| `explore1.py`, `smallest_fail.py` | first explorations |
| `analyze.py` | X_m and the intruders of one class (`analyze_*.log`) |
| `crude.py`, `fastcb.py` | (CB) and a fast climber for it |
| `rcb.py` | (RCB) |
| `exc.py` | (EXc): max flow deficit units → licences, and the principal Hall ratio |
| `treegreedy.py` | blocks, tree greedies, window-adaptive orders (subset dynamic programme), best order value |
| `tree_fail19.py` → `tree_fail19.log` | p = 19: for each last prime r a window with V(r) < 0; checks |
| `adaptive.py` → `adaptive1.log` | adaptive orders on sampled windows |
| `check_noorder.py` → `check_noorder.log` | windows where every order fails, checked on integers |
| `verify.py`, `certify.py` → `certify_*.log` | checks on actual integers |
| `inspect_nonexact.py`, `lic_d.py` → `lic_d.log` | the non-exact hosts a rule uses; (LIC-d) |
| `inv_graded.py`, `inv_graded_hard.py` → `inv_graded*.log` | INV-G |
| `abstract_climb.py` → `abstract*.log`; `tight_abstract.py` → `tight_abstract*.log` | abstract instances |
| `exh.py` → `exh_10_100.log`, `exh_101_140.log` | every rule at every window position |
| `campaign1.log`, `campaign_rcb1.log`, `campaign_exint1.log`, `campaign_final1.log` (partial), `campaign_final3.log` to `campaign_final7.log`, `campaign_noorder.log`, `campaign_noorder2.log` | campaign outputs |
