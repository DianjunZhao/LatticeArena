# Pion adaptive-support IUT synthetic calibration

**Deterministic-seed IID simulation only.** Each replication has 10,000 planned independent bounded score blocks and three comparisons. At fixed `m*=1.55`, each block is `+0.25` with probability `p` and `−0.25` otherwise, so its mean is `mu=0.5*p−0.25`. Prediction pairs realizing these values lie in the fixed domain `[0.1,3.0]` with `R=2.9`. The Markov helper uses the IID planning bound `gamma_ps=1`, stationary initial law, `alpha_score=.04`, `alpha_anchor=.01`, and a strict `.05` release gate. Fixed-support and target-adaptive reducers are compared with the same block means and family-one IUT component logic.

The null cases include one true null with two positive components, three true nulls, and a score-dependent target interval whose two possible intervals both contain the fixed `m*`. A separate negative control misses `m*` with designed probability `.009`; its on-coverage interval still depends on the first score. The two alternatives have means `.09` and `.12`. Wilson 95% intervals quantify Monte Carlo error for each displayed rate.

![Synthetic false-release and power rates](synthetic_null_power.png)

Text flow: `freeze two-point bounded score generator and fixed null m* -> sample IID planned blocks -> select a possibly score-dependent target interval -> compute fixed and adaptive endpoint IUT decisions -> report joint false release/power plus Wilson intervals -> separately count target-set coverage misses`. For covered random sets, the fixed true-null pointwise event controls joint release without requiring score/A* independence; missed-set probability is charged through `alpha_anchor`.

The target-adaptive route improves power in the chosen near-alternative synthetic design by shrinking the concentration radius with `lambda(t)`. Its calibrated false-release and power rates are specific to this IID two-point distribution, alpha ledger, target construction, and sample size. This does not establish performance for correlated Markov score blocks, nonstationary starts, learned score maps, source/anchor/E-reference bias, or production data. A hash-shaped receipt is not authenticated by this simulation.

The physical evidence denominator remains `planned/valid/failed/abstained = 1/0/0/1`; Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. Before any adapter use, separately calibrate under verified chain dependence and frozen schedule receipts, then close the actual anchor, target-set, E-reference, and common-bias gates.

Exact counts and Monte Carlo intervals are in `summary.json` and `calibration.csv`; input/source and artifact hashes are in `protocol.json` and `artifact_hashes.json`.
