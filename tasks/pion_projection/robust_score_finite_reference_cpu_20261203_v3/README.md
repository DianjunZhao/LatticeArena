# Pion finite-reference score envelope: synthetic mechanics check

**Synthetic CPU diagnostic only. No QCD correlators, gauge files, propagators, validation split, or sealed inputs were read. `physical_score=null`.**

The point score in v1 depends on a selected common reference mass. This toy fixes three reference IDs and uses the same paired synthetic risk draws for a baseline and one candidate. The candidate has risk centers `[2.0, 0.5, 0.77]` while the baseline center is 1, so the point ratio `risk(local)/risk(candidate)` is below one at the first reference and above one at the other two. The reference family is deliberately not presented as a confidence set.

The left plot shows all three paired score intervals against 100. The right panel shows the intended data flow from the joint PP/A4P boxes through shared block IDs to the simultaneous score envelope. The envelope crosses 100, so the result is inconclusive instead of selecting a favorable reference point. This validates only the score-set mechanics; it does not establish interval coverage or a physical ranking.

![Finite-reference score envelope and paired-block data flow](reference_ratio_envelope.png)

Text flow: `joint PP/A4P shape boxes -> ordered shared paired block IDs -> risk draws by shape/block/arm -> simultaneous intervals per shape/comparator -> union score envelope -> crosses 100 -> inconclusive`.

A separate `robust_score_reader.py` binds the ordered joint shape-family JSON, PP/A4P source bytes, coverage/reviewer receipts and paired risk-draw NPZ in one immutable snapshot. It checks the eight declared PP/A4P axes at t=2,3,4,5, positive PP intervals, shape/block order and source hashes. The receipt assertions, expected-hash authority and draw recomputation still require external review; its output stays diagnostic-only. Reducer and reader tests: `11 passed`. The report denominator is 3 shape points, 2,048 paired synthetic draw indices, 6,144 score replicas, and zero reference calibration panels.

Next steps require an independently covered, candidate-blind PP/A4P reference-shape family, dependence-aware calibration, model-discrepancy bounds, authenticated paired resample IDs, and tests against multi-state/signed-overlap stress spectra. Keep the v1 score null until its reference gate passes. Do not interpret these synthetic intervals as calibration evidence.
