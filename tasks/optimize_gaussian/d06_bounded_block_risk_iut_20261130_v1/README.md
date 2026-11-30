# Optimize D06 bounded-risk decision-only IUT

**Constructed CPU method diagnostic only. No gauge data, solver outputs, calibration split, GPU, or sealed IDs were read.**

## Decision and evidence

For `X_W in [0,1]`, `E[X_W]=0` implies `X_W=0` almost surely under the stationary law. A planned score above `epsilon_num` is therefore a positive-denominator witness if the stated absolute score-error receipt is valid. For each fixed contrast `X_c-(10/9)X_W`, use a one-sided Markov lower bound with `alpha_stationary=0.05-TV=0.049`; the IUT does not divide alpha across SLSQP and Chebyshev. Under any one fixed null component, joint release implies rejection of that component; adding the single scored-path TV cost gives a false-joint-release bound of 0.05. The output has no risk interval or ratio interval; the existing three-event Markov route remains necessary for numerical intervals.

|Scenario|IUT status|positive W witness|SLSQP contrast LCB|Chebyshev contrast LCB|paired P/V/F/A|
|---|---|---:|---:|---:|---|
|joint_pass|CONDITIONAL_IUT_JOINT_PASS|True|0.3389337865373144|0.43893378653731424|16384/16384/0/0|
|zero_trainable_risk|CONDITIONAL_IUT_JOINT_ABSTAIN|False|0.45004489764842537|0.5500448976484252|16384/16384/0/0|
|numerically_unresolved_risk|CONDITIONAL_IUT_JOINT_ABSTAIN|False|0.4500448976478696|0.5500448976478697|16384/16384/0/0|
|slsqp_contrast_null|CONDITIONAL_IUT_JOINT_ABSTAIN|True|-0.16106621346268576|0.43893378653731424|16384/16384/0/0|
|chebyshev_contrast_null|CONDITIONAL_IUT_JOINT_ABSTAIN|True|0.3389337865373144|-0.16106621346268576|16384/16384/0/0|
|trainable_failure_penalty|CONDITIONAL_IUT_JOINT_PASS|True|0.3388727513810643|0.43887275138106424|16384/16384/0/0|
|mismatched_block_ids|ABSTAIN_PAIRED_BLOCK_ID_MISMATCH|None|None|None|16384/0/0/16384|

## Text flow

`same macroblock IDs across W/SLSQP/Chebyshev -> planned failure gets X=1 -> X_W > epsilon_num witness? -> two fixed-contrast Markov LCBs (each alpha=0.049) -> both positive? -> joint pass/abstain`

The seven rows are deterministic constructed fixtures; their block denominators are code-path checks, not independent observations or estimated coverage. Mismatched IDs produce `ABSTAIN_PAIRED_BLOCK_ID_MISMATCH`; zero/near-zero denominator, either single comparator null, or a missing gap receipt prevents joint release. A failed W arm remains in the plan and receives score 1.

The reducer is conditional on a reviewed score-error bound, exact paired macroblock IDs, a justified pseudo-gap, and initial-law TV receipt. None is established by this diagnostic. Optimize remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed data closed.
