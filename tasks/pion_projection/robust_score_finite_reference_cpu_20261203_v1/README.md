# Pion finite-reference score envelope: synthetic mechanics check

**Synthetic CPU diagnostic only. No QCD correlators, gauge files, propagators, validation split, or sealed inputs were read. `physical_score=null`.**

The point score in v1 depends on a selected common reference mass. This toy fixes three reference IDs and uses the same paired synthetic risk draws for a baseline and one candidate. The candidate has risk centers `[2.0, 0.5, 0.77]` while the baseline center is 1, so the point ratio `risk(local)/risk(candidate)` is below one at the first reference and above one at the other two. The reference family is deliberately not presented as a confidence set.

The helper reserves `alpha_reference=0.01` and `alpha_score=0.04` within total alpha `0.05`; it applies a two-sided Bonferroni percentile interval over `3 × 1` reference/comparator cells, then reports the union envelope `[0.4798887591391889, 2.0855871037194884]`. The envelope crosses 1, so the correct result is inconclusive instead of selecting a favorable reference point. This validates only the score-set mechanics; it does not establish interval coverage or a physical ranking.

![Finite reference ratio envelope](reference_ratio_envelope.png)

Text flow: `finite reference IDs -> paired risk draws -> simultaneous intervals per reference/comparator -> union envelope -> crosses ratio 1 -> inconclusive`.

Next steps require an independently covered, candidate-blind PP/A4P reference-shape family, dependence-aware calibration, model-discrepancy bounds, authenticated paired resample IDs, and tests against multi-state/signed-overlap stress spectra. Keep the v1 score null until its reference gate passes. Do not interpret these synthetic intervals as calibration evidence.
