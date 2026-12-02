# settle_M: Statement (M) is false (p = 113; also 101 and 151)

*12 November 2026. An exact computation, run by the coordinating session after agent B (`attackB_break/`) saw a trend. It has been checked several ways, listed below, but it has not been refereed.*

## Result

Statement (M) of Section 9.9 fails for **p = 113, L = 3·10¹⁸**:

* **Window.** The centred window J = N + [−a, a′], with a = ⌊(L − 1)/2⌋ and a′ = L − 1 − a. N is divisible by q^e > L for every prime q < 113, for example N = ∏_{q<113} q^{⌈log_q L⌉+1}.
* **Up-set.** U = {113-smooth m > X}, with X = ⌊L/1356⌋ = 2,212,389,380,530,973.
* **Sources.** S = #{u ≤ L : u not 113-smooth, m_113(u) > X} = **214,941,171,975**.
* **Hosts.** H = #{b ∈ J : m_113(b) > X} = **214,744,268,486**.
* **Shortfall.** H − S = −196,903,489.

Every source u must be sent to a multiple of m_113(u), and such a multiple has 113-smooth part greater than X. So an injection would need H ≥ S. It does not exist, and (M) fails.

Further failures, and values just short of failure (E/A is the share of the allowance used; E/A > 1 ⟺ H < S):

| p | L | X = ⌊L/t⌋, t | H − S | E/A | status |
|---|---|---|---|---|---|
| 113 | 2·10¹⁸ | t = 1356 | > 0 | 0.99552 | holds |
| 113 | 3·10¹⁸ | t = 1356 | −196,903,489 | 1.00546 | **fails**, certified with 2 splits |
| 113 | 10¹⁹ | t = 1356 | −1,888,244,167 | 1.03460 | **fails**, certified with 2 splits |
| 101 | 10¹⁹ | t = 1212 (X = 8,250,825,082,508,250) | −122,240,591 (H = 145,768,280,312; S = 145,890,520,903) | 1.00555 | **fails**, certified with 2 splits (13 November; `../restricted_M/certify_101_1e19.log`) |
| 151 | 10¹⁸ | t = 1963 | > 0 | 0.99820 | holds |
| 151 | 10¹⁹ | t = 1963 (X = 5,094,243,504,839,531) | −9,747,050,893 (H = 1,073,697,076,550; S = 1,083,444,127,443) | 1.06039 | **fails**, certified with 2 splits |
| 83 | 10¹⁹ | t = 913 | > 0 | 0.96245 | holds, still rising |
| 61 | 10¹⁹ | t = 732 | > 0 | 0.85371 | holds, still rising |

The full profiles over t are in `push_*.log` and `push_*console.log`.

## Formula

Write Ψ(y) for the number of p-smooth n ≤ y, and G(y) = #{u ≤ y : m_p(u) > X}.

* In the centred window, m_p(N + i) = m_p(|i|) for 0 < |i| ≤ a′, and m_p(N) > X. So H = G(a) + G(a′) + 1.
* S + A = G(L), where A = Ψ(L) − Ψ(X) counts the smooth u in (X, L].
* For a smooth m > X, the cofactors u/m are rough and below L/X. If L/X < p², such a cofactor is 1 or a prime r ≥ p. Hence

  G(y) = (Ψ(y) − Ψ(X))⁺ + Σ_{primes r ≥ p} (Ψ(⌊y/r⌋) − Ψ(X))⁺,  and  S = Σ_{primes r ≥ p} (Ψ(⌊L/r⌋) − Ψ(X))⁺.

Ψ is counted exactly by meet in the middle. The primes below p are split into S1 (small) and S2 (large), and

  Ψ(x) = Σ_{S2-smooth m₂ ≤ x} #{S1-smooth m₁ ≤ ⌊x/m₂⌋}.

The code uses numpy uint64 arrays (exact below 1.8·10¹⁹) and binary search.

## Checks

1. `validate.py` has three parts, all passing:
   * Ψ by meet in the middle against the full list of smooth numbers, with four splits;
   * the Ψ formula against the sieve formula E = Σ_{m ≤ X smooth}[Φ(a/m) + Φ(a′/m) − Φ(L/m)] for L up to 10⁷;
   * both against **brute force on the actual integers** of CRT-built centred windows (p = 23, 47, 61; L = 3001, 6001, 4000). This includes the window model m_p(N + i) = m_p(|i|) itself.
2. **Agent B's independent code** (`attackB_break/centred_big.py`, Legendre recursion for Φ) is reproduced exactly at L = 10¹⁴ for p = 61, 83 and 113 (0.660, 0.708, 0.731).
3. `bigcheck.py` checks the uint64 counting near 10¹⁹ against a pure-Python big-integer count, with no numpy. It covers 10 values, including values above 2⁶³ and 2⁶⁴ − 1, for three prime sets and three splits each. All agree.
4. `certify.py` recomputes H, S and A for each failing case with **two different splits of the primes** (S1 = primes ≤ 31 and S1 = primes ≤ 37). The counts are identical (`certify_113_3e18.log`, `certify_113_1e19.log`, `certify_151_1e19.log`).

## What it means (see also HANDOFF.md, latest entry)

* **Broken:** Statement (M) for p = 113 and 151. So is any proof of (M) for all p. So is the "remaining target" of the referee-14 reduction, since (113, 3·10¹⁸) is inside its range.
* **Still a correct implication:** Theorem G; its hypothesis is false.
* **Not affected:**
  * Theorems H and H′ ((M) for p ≤ 17);
  * Lemma 9.24, Proposition 9.25, Theorem E, and the n ≤ 24 proof;
  * (M₂) and the four-factor reduction. Every source here has a 113-smooth part above 2·10¹⁵, so it has at least eight prime factors below p, while (M₂) only involves sources with at most two.
  * The hinge inequality (H_2), which is not refuted.
* **Settled on 13 November (see `../restricted_M/NOTES.md`): the restricted (M) is false too.** The text below was written before that.
* **Open, and now the right question:** a **restricted (M)**, matching any set of at most n sources at lengths L up to about n³. That is all the application to Erdős's question uses. This counterexample is diffuse: about 2·10¹¹ sources with a 0.09% shortfall. Whether a violating set of size n exists at these lengths is not known.

## Files

* `centred_psi.py`: the counter and the formula.
* `push.py`: scans over L and t. Logs `push_113.log`, `push_113_bisect.log`, `push_151.log`, `push_83.log`, `push_61.log`, and the console copies `push_113_large_console.log` and `push_more_console.log`.
* `certify.py`: the two-split certificates. Logs `certify_*.log`.
* `validate.py`, `bigcheck.py`: the checks above.
* `fmt.py`: a formatting helper for the logs.
