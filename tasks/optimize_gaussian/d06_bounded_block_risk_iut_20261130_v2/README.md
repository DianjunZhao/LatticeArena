# Optimize D06 bounded-risk decision-only IUT

**Constructed CPU method diagnostic only. No gauge data, solver outputs, calibration split, GPU, or sealed IDs were read.**

## Decision and evidence

For `X_W in [0,1]`, `E[X_W]=0` implies `X_W=0` almost surely under the stationary law. A planned observed score above `epsilon_num` witnesses positive exact risk only when the receipt bounds each arm's absolute score error. For each fixed contrast `X_c-(10/9)X_W`, the lower bound subtracts `(1+10/9)*epsilon_num` and a separate float64 contrast/reduction margin after the one-sided Markov radius. The IUT does not divide alpha across SLSQP and Chebyshev. Under any one fixed null component, joint release implies rejection of that component; adding the single scored-path TV cost gives a false-joint-release bound of 0.05. The output has no risk interval or ratio interval; the existing three-event Markov route remains necessary for numerical intervals.

|Scenario|IUT status|positive W witness|SLSQP LCB before margin|SLSQP final LCB|Chebyshev final LCB|paired P/V/F/A|
|---|---|---:|---:|---:|---|
|joint_pass|CONDITIONAL_IUT_JOINT_PASS|True|0.3389337865373144|0.33893378653135897|0.43893378653135884|16384/16384/0/0|
|zero_trainable_risk|CONDITIONAL_IUT_JOINT_ABSTAIN|False|0.45004489764842537|0.45004489764246997|0.5500448976424698|16384/16384/0/0|
|numerically_unresolved_risk|CONDITIONAL_IUT_JOINT_ABSTAIN|False|0.4500448976478696|0.4500448976419142|0.5500448976419142|16384/16384/0/0|
|slsqp_contrast_null|CONDITIONAL_IUT_JOINT_ABSTAIN|True|-0.16106621346268576|-0.1610662134686412|0.43893378653135884|16384/16384/0/0|
|chebyshev_contrast_null|CONDITIONAL_IUT_JOINT_ABSTAIN|True|0.3389337865373144|0.33893378653135897|-0.1610662134686412|16384/16384/0/0|
|trainable_failure_penalty|CONDITIONAL_IUT_JOINT_PASS|True|0.3388727513810643|0.3388727513751089|0.43887275137510884|16384/16384/0/0|
|mismatched_block_ids|ABSTAIN_PAIRED_BLOCK_ID_MISMATCH|None|None|None|None|16384/0/0/16384|
|per_arm_numerical_error_boundary_null|CONDITIONAL_IUT_JOINT_ABSTAIN|True|0.1613066140293643|-0.04980449708559113|-0.04980449708559113|16384/16384/0/0|

## Text flow

`same macroblock IDs across W/SLSQP/Chebyshev -> planned failure gets X=1 -> X_W > epsilon_num witness? -> two fixed-contrast Markov LCBs (each alpha=0.049) -> both positive? -> joint pass/abstain`

The eight rows are deterministic constructed fixtures; their block denominators are code-path checks, not independent observations or estimated coverage. The last row is a boundary-null arithmetic negative control: true scores `(0.45,0.50,0.50)` have zero contrasts, but observed scores `(0.35,0.60,0.60)` have positive nominal LCBs unless the per-arm numerical-error margin is applied. Mismatched IDs produce `ABSTAIN_PAIRED_BLOCK_ID_MISMATCH`; zero/near-zero denominator, either single comparator null, or a missing gap receipt prevents joint release. A failed W arm remains in the plan and receives score 1.

The reducer is conditional on a reviewed score-error bound, exact paired macroblock IDs, a justified pseudo-gap, and initial-law TV receipt. None is established by this diagnostic. Optimize remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed data closed.
