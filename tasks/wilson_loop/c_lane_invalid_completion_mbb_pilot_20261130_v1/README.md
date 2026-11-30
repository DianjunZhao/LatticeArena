# C-lane invalid-draw MBB pilot

This independent-seed CPU screen compares valid-only linear quantiles with the worst-completion order interval using the **same** circular MBB draws at frozen `L={2,5,10}`. It uses `B=10,000` draws, `alpha=0.025`, invalid-fraction gate `1%`, and half-width gate `0.02`. Nested injected failures are value-independent; the near-zero loop scenario also creates natural log-invalid bootstrap draws.

Run contract: **goal** compare invalid-draw handling under two synthetic Markov strata; **inputs** fixed-seed four-feature AR(1) panels and no Wilson data; **deliverable** per-L intervals, outer coverage/yield, denominator ledger, and figure; **done when** all scenario/method/failure cells satisfy `planned = valid + failed + abstained`, outputs are hashed, and the pilot remains explicitly non-certifying.

The left chart reports empirical coverage among emitted MBB hulls with Wilson 95% Monte Carlo intervals. The right chart reports the fraction of all planned outer panels that emitted an interval. In each outer panel, nonpositive original sample means count as failed; a source-valid panel that fails any component/hull gate counts as abstained. `panel_results.csv` records the outer `planned/valid/failed/abstained` partition for each scenario, failure rate, and method. `blocklength_results.csv` keeps each L and its inner planned/valid/invalid draw counts.

![Coverage and yield](coverage_and_yield.png)

Text flow: `independent AR(1) panel -> same circular MBB draws for L=2/5/10 -> nested independent failure masks -> valid-only quantile vs planned worst-completion ranks -> per-L invalid/precision gates -> L hull -> outer planned/valid/failed/abstained and coverage/yield`.

This is **not** a calibration certificate: it has only 120 panels per DGP, two Gaussian strata, and an injected failure mechanism in addition to natural log-invalid draws. It does not establish coverage for real Wilson loops, the updater, the `L={2,5,10}` family generally, or the frozen C primary reader. It cannot promote `physical_score`; C/F remain `NOT_READY/UNCERTIFIED`, sealed inputs stay closed, and no GPU/QUDA was used. The current primary reader and protocol are unchanged.

Reproduce from the repository root with `python -m tasks.wilson_loop.c_lane_invalid_completion_mbb_pilot`.
