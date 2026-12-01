# D06 q-to-bounded-score numerical error diagnostic

**Synthetic CPU arithmetic diagnostic only.** No production measurements, gauge fields, optimizer outputs, GPU, or sealed IDs were read. `physical_score=null`; the boxes and receipts in this report do not authenticate production operands.

## What the helper proves conditionally

The current contracts define `q=C_theta(t)/(A_theta*f0(t))` and the bounded D06 block score as the average of `ell(q)=min((q-1)^2,1)` over `t=(2,3,4,5)`. For positive `A` and `f0` boxes, the ratio enclosure takes the exact rational extrema of the four corners `C±/(A± f0±)` and rounds endpoints outward to binary64. The loss image of each q interval is then bounded exactly with `Fraction`; clipping at 0 and 2 is handled explicitly. The code compares the stored binary64 score against the resulting block interval and takes the worst per-arm/per-block absolute error as `epsilon_num`.

Independently, `ell` is globally 2-Lipschitz, so `0.5 * sum_t max(|q-l|, |u-q|)` plus the observed binary64 score-evaluation error is a looser cross-check. Every plotted direct bound is checked not to exceed that envelope. An optimizer failure remains in its assigned denominator with score exactly 1 and contributes zero arithmetic error for that override.

## Scenario values

|Scenario|Status|epsilon_num|2-Lipschitz + evaluation check|failed score overrides|planned/scored/failed override/abstained cells|
|---|---|---:|---:|---:|---|
|smooth_interior|CONDITIONAL_Q_TO_SCORE_ERROR_BOUND_DERIVED|4.40081e-16|3.10906e-15|0|3/3/0/0|
|near_one|CONDITIONAL_Q_TO_SCORE_ERROR_BOUND_DERIVED|5.86516e-26|1.06581e-14|0|3/3/0/0|
|clipping_plateau|CONDITIONAL_Q_TO_SCORE_ERROR_BOUND_DERIVED|0|2.13163e-14|0|3/3/0/0|
|failure_override|CONDITIONAL_Q_TO_SCORE_ERROR_BOUND_DERIVED|4.40081e-16|3.10906e-15|1|3/3/1/0|
|denominator_box_crosses_zero|ABSTAIN_DENOMINATOR_BOX_NOT_STRICTLY_POSITIVE|null|n/a|0|12/0/0/12 ratio boxes|

![D06 numerical error bars and abstention flow](numeric_error_bound_diagnostic.png)

The smooth and near-one cases probe sensitivity where the loss changes most; the clipping case stays above q=2 so its loss is identically one; the failure case checks the predeclared maximum-score override. If any operand denominator interval includes zero, the helper abstains for the whole submitted batch rather than reporting a partial maximum. The diagnostic has scenario-call planned/valid/failed/abstained = `5/4/0/1`; q-operand-box planned/valid/failed/abstained = `48/48/0/0`; score-cell planned/scored/failed-optimizer-outcome/abstained = `12/12/1/0`; physical measurement count = `0`.

## Exact scope boundary

The helper closes the conditional map `reviewed operand boxes -> outward q boxes -> exact bounded-loss image -> epsilon_num`; it does not prove the boxes contain the values produced by the evaluator. A production receipt still needs immutable raw `C`, `A`, and independent-reference `f0` bytes per configuration/time/arm, ratio and score-function source hashes, paired macroblock IDs, failure/recovery denominator, and an independently reviewed enclosure-generation method. The error margin for the IUT's later contrast/reduction arithmetic remains separate. If any `A` or `f0` lower bound is nonpositive, emit no epsilon and keep the IUT abstained. D06 and the full Optimize result remain `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed data closed.

The code flow is: `immutable C/A/f0 bytes -> independently reviewed outward boxes -> this exact interval helper -> receipt bound to q/map/score/IUT sources and arm/block IDs -> IUT decision`; only the middle arithmetic segment is demonstrated by this synthetic report.
