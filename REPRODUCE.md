# Reproducing the small checks

Each command below is the "small check" from the status table in `README.md`, run from the folder named, for this release (2 December 2026). The runs used a copy of `code/` exactly as published.

Environment: Windows 11, Python 3.14.7, NumPy 2.5.4 (SciPy, SymPy and networkx installed), `PYTHONUTF8=1`. Times are wall-clock on one desktop.

Long output lines are cut at 400 characters.

## Row 1: g(n) ≤ 2n for n ≤ 24 (exhaustive windows, M = 30 and 34)

From `code/n_le_24/referee6`: `python exhaustive2.py 30 34 --nproc 4` (exit code 0, 2s)

```
M=30 survivors=19 effective period=360360 windows=360360 greedy-fail(exact recheck)=0 max|K|=19 VIOLATORS=0 0.6s
M=34 survivors=22 effective period=12252240 windows=12252240 greedy-fail(exact recheck)=0 max|K|=22 VIOLATORS=0 1.1s
total time 1.9
```

## Row 2: Theorem E (every window position, 25,938 cases)

From `code/theorem_E`: `python hinge10.py exh` (exit code 0, 67s)

```
exhaustive: 25938 (P, M) cases, every window position; Delta_min < z2 - Lambda in 0
  smallest gap Delta_min - (z2 - Lambda): (0, 6, (2, 3), 1, 1, 0)
```

## Row 3: Lemma H (every window position, prod H ≤ 300)

From `code/lemmaH_propT/referee16`: `python lemmaH_exhaustive.py 300` (exit code 0, 0s)

```
Lemma H exhaustive: 103 sets H of primes < 50 with prod H <= 300
windows (H, L, x) checked: 7055814
failures: 0
(H, L) with RHS > 0 and slack 0 (p = next prime): 0
largest RHS/LHSmin (p = next prime): (0.76875, ((2, 3, 5, 7), 11))
largest deficit(L)/s(L) among (H,L) with RHS > 0 (fraction of the allowance used; <= 1 means Lemma H holds): (0.16666666666666666, ((2, 3), 5, 10))
time 0.1s
```

## Row 4: the identities in the proof of Theorem G

From `code/theorem_G`: `python check_M/check_M.py rand 60 20 1` (exit code 0, 1s)

```
done MMAX=60 N=20 seed=1 match=True
  F_tight = 3
  M1 = 27
  PC = 146
  PC_fail = 17
  inst = 20
  pj = 356
  pj_high = 1004
  wkind0 = 4
  wkind1 = 2
  wkind2 = 3
  wkind3 = 4
  wkind4 = 4
  wkind5 = 3
```

`PC` and `PC_fail` are the positive control: the script adds the p-smooth numbers as sources, which must make the matching fail in some windows, to show that the matcher can detect a failure. No other `*_fail` counter appears, so every identity held; `match=True` is the cross-check against `hinge19.py`.

## Row 5: Theorems H and H′ (an order of the primes for p = 13 and 17)

From `code/theorems_H_Hprime`: `python hinge29.py 17 13` (exit code 0, 0s)

```
p=13 size 1: good [[2], [3], [5], [7], [11]] ; bad []
p=13 size 2: good [[2, 3], [2, 5], [2, 7], [2, 11], [3, 5], [3, 7], [3, 11], [5, 7], [5, 11], [7, 11]] ; bad []
p=13 size 3: good [[2, 3, 5], [2, 3, 7], [2, 3, 11], [2, 5, 7], [2, 5, 11], [2, 7, 11], [3, 5, 7], [3, 5, 11], [3, 7, 11], [5, 7, 11]] ; bad []
p=13 size 4: good [[2, 5, 7, 11], [3, 5, 7, 11]] ; bad [([2, 3, 5, 7], (19, 3)), ([2, 3, 5, 11], (43, 9)), ([2, 3, 7, 11], (103, 25))]
p=13: ORDER FOUND [11, 7, 5, 2, 3]  =>  (M) holds for p=13
p=17 size 1: good [[2], [3], [5], [7], [11], [13]] ; bad []
p=17 size 2: good [[2, 3], [2, 5], [2, 7], [2, 11], [2, 13], [3, 5], [3, 7], [3, 11], [3, 13], [5, 7], [5, 11], [5, 13], [7, 11], [7, 13], [11, 13]] ; bad []
p=17 size 3: good [[2, 3, 5], [2, 3, 7], [2, 3, 11], [2, 3, 13], [2, 5, 7], [2, 5, 11], [2, 5, 13], [2, 7, 11], [2, 7, 13], [2, 11, 13], [3, 5, 7], [3, 5, 11], [3, 5, 13], [3, 7, 11], [3, 7, 13], [3, 11, 13], [5, 7, 11], [5, 7, 13], [5, 11, 13], [7, 11, 13]] ; bad []
p=17 size 4: good [[2, 3, 5, 7], [2, 3, 5, 11], [2, 3, 5, 13], [2, 3, 7, 11], [2, 3, 7, 13], [2, 3, 11, 13], [2, 5, 7, 11], [2, 5, 7, 13], [2, 5, 11, 13], [2, 7, 11, 13], [3, 5, 7, 11], [3, 5, 7, 13], [3, 5, 11, 13], [3, 7, 11, 13], [5, 7, 11, 13]] ; bad []
p=17 size 5: good [[3, 5, 7, 11, 13]] ; bad [([2, 3, 5, 7, 11], (19, 2)), ([2, 3, 5, 7, 13], (19, 2)), ([2, 3, 5, 11, 13], (31, 5)), ([2, 3, 7, 11, 13], (31, 5)), ([2, 5, 7, 11, 13], (73, 18))]
p=17: ORDER FOUND [13, 11, 7, 5, 3, 2]  =>  (M) holds for p=17
```

## Row 6: the counterexample to Statement (M) at p = 113, L = 3·10¹⁸

From `code/M_counterexample/settle_M`: `python certify.py 113 3e18 1356 11 12` (exit code 0, 40s)

```
  [psi p=113] S1 = primes <= 31 (79,072,398 numbers), S2 = 18 primes (9,225,897 numbers), built in 1.9s
{"p": 113, "L": "3000000000000000000", "t": 1356, "X": 2212389380530973, "k1": 11, "S1_primes_upto": 31, "H": 214744268486, "S": 214941171975, "A": 36072060471, "E": 36268963960, "E_over_A": 1.0054586149620786, "H_minus_S": -196903489, "secs": 23.5}
  [psi p=113] S1 = primes <= 37 (143,550,423 numbers), S2 = 17 primes (5,343,669 numbers), built in 3.4s
{"p": 113, "L": "3000000000000000000", "t": 1356, "X": 2212389380530973, "k1": 12, "S1_primes_upto": 37, "H": 214744268486, "S": 214941171975, "A": 36072060471, "E": 36268963960, "E_over_A": 1.0054586149620786, "H_minus_S": -196903489, "secs": 16.0}
SPLITS AGREE
HALL VIOLATED: hosts H < sources S, so Statement (M) fails for this window
```

Both splits of the primes give `"H_minus_S": -196903489`, the certified shortfall.

## Row 7: Erdős #709, h(7) = 6

From `code/erdos709/referee_h`: `python hsearch.py 7` (exit code 0, 0s)

```
{"k": 7, "order": "lex", "distinct": true, "weak": false, "full": false, "target_start": 0, "best": 6, "best_T": [[0, 1, 2], [0, 2, 3], [0, 3, 5], [0, 4, 6], [1, 3, 4], [2, 5, 6]], "nodes": 2030, "dd_calls": 10730, "by_size": {"0": 1, "1": 29, "2": 240, "3": 753, "4": 827, "5": 179, "6": 1}, "seconds": 0.04, "witness_U": [0, 1, 2, 4, 7, 8, 14], "witness_D": [1, 2, 3, 4, 6, 7], "witness_|D|": 6}
```

