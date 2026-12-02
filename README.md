# Erdős Problem #708: partial results, a counterexample, and the code behind them

**What this is.** These are partial results on [Erdős Problem #708](https://www.erdosproblems.com/708), plus one small result on #709. Each claim comes with the code and the logs that support it.

**AI disclosure.** This material was produced with Claude, an AI system by Anthropic. Its proofs were checked by independent AI referee agents and by computer. **It has not been read by a human mathematician.** A referee "pass" below means a separate AI agent that:
* was given the text but no earlier verdict;
* re-derived the proofs by hand;
* tested them with code it wrote itself.

The referee reports are in `referee_reports/`. A pass is not a substitute for human review.

**Erdős #708 is not solved here.** Erdős asked whether g(n) ≤ (2 + o(1))n, or even g(n) ≤ 2n. Neither is proved here, and as far as we know neither is proved anywhere.

## Notation

* A is a set of n integers ≥ 2, with largest element M.
* I is any window of M consecutive integers.
* g(A, x) is the least |B| with B ⊆ I and ∏A | ∏B.
* g(n) is the maximum of g(A, x) over all such A and windows.
* The **hinge inequality (H_c)** is from H. Chen's work: Σ_{k ≤ M} (w(k) − c)⁺ ≤ Σ_{b ∈ I} (w(b) − 1)⁺ for every completely additive w with prime weights in [0, 1].

The full write-up is `note/erdos708_note.md`; section numbers below refer to it.

## Prior work, and what is *not* new here

* **Theorem R is not new.** It says the hinge route loses only a lower-order term: (H_c) ⟹ g(n) ≤ cn + O(n / log n), hence 9.7n and 8.83n. Ziming Wang proved this first: [`science-prince/erdos-708-interval-divisor-covers`](https://github.com/science-prince/erdos-708-interval-divisor-covers), v1.0.0, 21 October 2026. It was found here independently, and priority is Wang's. Wang's paper also bounds the case where the source primes number at most five in total: fractional cost ≤ 2n, integer cost ≤ 2n + 4.
* The best Lean-checked bound, g(n) ≤ 12n, and the hinge inequality thresholds are H. Chen's: [`chy4pro/erdos-708-explicit-upper-bounds`](https://github.com/chy4pro/erdos-708-explicit-upper-bounds). Chen's version 14 (September 2026) also proves (H_2) for weights supported on at most four primes, and for several five-prime configurations.

## Status of each claim

Runtimes are for one ordinary desktop. The "small check" command runs in seconds to a few minutes; `REPRODUCE.md` has the exact output of every smoke test.

| # | Claim | Where in the note | Status | Evidence | Small check (from the folder named) and expected output | Full check |
|---|---|---|---|---|---|---|
| 1 | **g(n) ≤ 2n for every n ≤ 24** (Theorem S″; n ≤ 18 in 7.2–7.3) | Section 7, esp. 7.5 | Proved in the note. **Two** AI referee passes for 7.5: referee 6, whose verdict is recorded only in the note, and referee 7, report in `referee_reports/`. One pass each for 7.1–7.4. | `code/n_le_24/` (the author's searches, the first referee's engine in `referee6/`, the second referee's code in `referee7/`); `logs/n_le_24/` | `code/n_le_24/referee6`: `python exhaustive2.py 30 34 --nproc 4` → one line per M, each ending `VIOLATORS=0` | Every window for every M ≤ 75: hours on 10 cores (M = 65 alone: 17 min). About 650 million sampled windows up to M = 3,000: a few hours. |
| 2 | **Theorem E**: (H_2) holds for **every 0/1 weight**, i.e. for every set of primes, every M and every window | Section 9.7 (Theorems D, E; Lemmas 9.12, 9.13) | Proved. One AI referee pass (referee 10): "I found no error". | `code/theorem_E/` (`hinge08.py`, `hinge10.py`, and the referee's code in `referee10/`); `logs/theorem_E/` | `code/theorem_E`: `python hinge10.py exh` → minimum of Δ over every window never below z₂ − Λ, no violation | The referee's runs total about 1 hour. |
| 3 | **Lemma H** (Lemma 9.24) and **Proposition T** (Proposition 9.25): g(A, x) < 2n + π(Y − 1) when every element of A whose prime factors are all below Y has Ω ≤ 3 | Section 9.10 | Proved. One AI referee pass (referee 16): both "correct as written". | `code/lemmaH_propT/referee16/`; `logs/lemmaH_propT/` | `code/lemmaH_propT/referee16`: `python lemmaH_exhaustive.py 300` → `failures: 0` | Lemma H at every window position for products ≤ 20,000 (7·10¹⁰ windows): about 6 minutes. Proposition T on 8.5·10⁹ windows: a few minutes per run. |
| 4 | **Theorem G** (an implication only): Statement (M) ⟹ (H_2) for every weight in [0, 1], with multiplicity | Section 9.9 | Proved. One AI referee pass (referee 12): "correct". **The hypothesis (M) is false in general (row 6), so Theorem G does not give (H_2).** | `code/theorem_G/` (`check_M/check_M.py` checks every identity in the proof; `referee12/`); `logs/theorem_G/` | `code/theorem_G`: `python check_M/check_M.py rand 60 20 1` → every identity holds, 0 failures | Referee 12's runs total about 12 minutes. |
| 5 | **Theorems H and H′**: (M) holds for every prime p ≤ 17, so (H_2) holds for every weight supported on the primes up to 17 | Section 9.9 (Propositions 9.22, 9.23) | **Not refereed.** A referee pass (referee 18 was started on 17 November 2026 but stopped without a report; its partial code and logs are in `working_archive/referee18/`). The computation is exact and was done in two ways. | `code/theorems_H_Hprime/` (`hinge28.py`, `hinge29.py`, `hinge30.py`); `logs/theorems_H_Hprime/` | `code/theorems_H_Hprime`: `python hinge29.py 17 13` → for p = 13 and 17, an order of the primes whose sets all satisfy (R_S) (the decreasing order works) | Seconds. For p = 19 no order works (`hinge29_p19.log`). |
| 6 | **Statement (M) is false**: p = 113, L = 3·10¹⁸, centred window, up-set {m_113 > X} with X = ⌊L/1356⌋. Sources S = 214,941,171,975 > hosts H = 214,744,268,486. It also fails at p = 101, 113 and 151 at L = 10¹⁹. **The restricted (M)** (only the at most n sources from a set A) fails too, at n ≈ 1.46·10¹¹ (p = 101, L = 10¹⁹). | Section 9.9, after Statement (M) | Computed exactly. Each certificate was recomputed with two different splits of the primes, which agree. Referee 17 reproduced the p = 113 counts with its own counter and confirmed the restricted-(M) claims, with one repair to the conclusion. The share of unplaceable sources at much larger n comes from a model (Hildebrand–Tenenbaum saddle point) checked against exact values, plus model-free lower bounds at four cases; that part is heuristic. | `code/M_counterexample/settle_M/`, `code/M_counterexample/restricted_M/` (with `referee17/`); `logs/M_counterexample/` | `code/M_counterexample/settle_M`: `python certify.py 113 3e18 1356 11 12` → two JSON lines with `"H_minus_S": -196903489`, then `SPLITS AGREE` (about 1–2 minutes, a few GB of RAM) | All certificates: about 10 minutes. The profile scans in `push_*.log`: tens of minutes. |
| 7 | **Erdős #709: f(8) = f(9) = 3** (with f(1..7) = 1, 2, 2, 2, 2, 3, 3) | `code/erdos709/RESULTS.md` | One AI referee pass (`referee_h`) confirmed h(7) = 6, h(8) = 8 and f(8) = f(9) = 3, with two exact methods and integer certificates. The proof of f(n) ≤ 2 for n ≤ 5 had not been refereed when this package was made. | `code/erdos709/` (`referee_h/`, the scout's `scout/h3ap.py`); `logs/erdos709/` | `code/erdos709/referee_h`: `python hsearch.py 7` → h(7) = 6 | k = 8 by two methods: about 1.5 minutes each. The scout's search for k = 8: about 5 minutes. |

Other refereed material in the note, with reports in `referee_reports/`:
* Theorem R′ and the 0/1 case for Σ 1/p ≤ 1/2 (Sections 9.1–9.3, referee 8);
* Theorem C (Section 9.6, referee 9);
* an asymptotic reduction (referee 14). It is not in the note, and the (M) counterexample has superseded it.

Referees whose report exists only as a summary in the note: Theorem R (Sections 2–3), Lemma M (Section 6), Sections 7.1–7.4, and the first pass on 7.5. The texts each referee was given are in `referee_reports/texts_reviewed/`.

## Layout

```
README.md          this file
SUMMARY.md         a readable summary of every result and the open questions
REPRODUCE.md       the small checks above, run for this release, with their output
LICENSE_TODO.md    the licence is not chosen yet
note/              the full write-up (erdos708_note.md)
code/<claim>/      scripts per claim; referee folders inside hold each referee's own code
logs/<claim>/      the logs cited above (file names keep their origin: referee6_…, largeM_…, …)
referee_reports/   the AI referee reports, and the texts they were given
working_archive/   the complete working folder: every exploratory script, log, unfinished referee pass and dead end
```

`working_archive/` is the raw working folder as it was left, kept so that nothing is lost. `HANDOFF.md` there is the running log of the work, including the dead ends and the ideas not yet tried. Its newest parts, `directions/` and `weight_order/` (13 November 2026), are computations that have not been refereed and are not in the note. Statements in the archive may have been superseded; where they differ, the note and this README take precedence. The survey in `applications_survey/` is included without its downloaded copies of erdosproblems.com pages.

Requirements: Python 3.12 or later, NumPy, and for some scripts SciPy, SymPy and networkx. Scripts that use `multiprocessing` take a process count. On Windows, set `PYTHONUTF8=1`, because several scripts print non-ASCII symbols.
