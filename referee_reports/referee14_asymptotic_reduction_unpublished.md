# Referee 14 report (12 November 2026)

*Saved by the coordinating session from the text the referee agent returned. The referee was an AI agent, not a human. Its own scripts and logs are in this folder (`ref14_check.py`, `ref14_log.txt`, `ref14_lambda.py`, `ref14_lambda_log.txt`).*

**Overall.** No mathematical error found in Propositions A, B, C, Corollary D, the Theorem or the Remark of `paper_under_review.md`. Each follows from the cited results as written. The Theorem is conditional on two outside facts the referee did not verify (Chen's "M ≥ 8n³ ⇒ 2n" and de Bruijn's estimate for Ψ(x, (log x)^a)) and on Statement (M*), and it is purely asymptotic.

**Verdicts.** Proposition A: correct as written. Proposition B: correct as written. Proposition C: correct as written (the bound per class can be improved by one, to Ψ_p(ℓ) − 2). Corollary D: correct as written. Theorem: correct as written, conditional as above. Remark: correct.

**Imprecisions to repair (none affects the logic).**
* Proposition B: the sum Σ z_p δ_{p,j} runs over z_p > 0 and p^j ≤ M.
* Corollary D: say "with the S′, φ of Proposition C".
* Theorem: apply de Bruijn at x = 8n³ and use monotonicity, so that the o(1) is uniform over 2n < M < 8n³; the lower bound A₀ > 1 is only needed for the form of the citation; P₀ ≥ 2 holds only for large n and this should be said.
* Remark: since (M*) is only needed for n ≥ n₀, the primes p ≤ (log n₀)^{A₀} are never needed.

**Computations (referee's own code).** Proposition C: 32,201 windows for 22 primes from 2 to 199 with L ≤ 2,600, and 213,816 windows exhaustively over positions for p from 3 to 13: no violation; largest ratio of sources left out to the bound 0.143. The middle step (Z_p(K) ≥ Φ_p(ℓ) − |Q| − Λ and |Q| + Λ ≤ Ψ_p(ℓ) − 1) in 17,100 windows, p ≤ 53: no violation, equality in the first in 360 cases. Proposition B: 14,703 single steps and 250 full trials with random weights: no violation, smallest slack 0. Corollary D: 1,313 pairs. Exact hosts do leave sources out (for example p = 7, L = 13, x = 23), so the defect term is not vacuous.

**Size of the error term.** At n = 10⁶ with A₀ = 1.2 the bound E_small is about 10^10.1, far above n. E = o(n) is true only asymptotically, with very slow convergence; the Theorem says nothing at any accessible n.

**Not checked.** The two outside facts; the cited results of the note (taken as given); Proposition A numerically; Statement (M*) itself.
