# Pion bounded-score decision-only IUT diagnostic

**Synthetic method evidence only. No gauge configurations, propagators, sealed inputs, GPU, or QUDA were read. `physical_score=null`; this does not certify an anchor or score chain.**

## Result

The screen used `10,000` planned replicates in each scenario, `16,384` IID score blocks per replicate, and a target set whose miss event depends on the first score state. The exact marginal anchor coverage is 0.99 by construction. Exact per-replicate outcomes and hashes are retained in `replicate_results.csv`, `summary.json`, and `protocol.json`.

|Scenario|True score means at fixed m*|Anchor coverage|IUT releases|Six-endpoint releases|
|---|---:|---:|---:|---:|
|boundary_null|[0.04999999999999999, 0.2, 0.22499999999999998]|9908/10000|0/10000 (0.0000; Wilson95 [0.0, 0.00038399837067659573])|0/10000 (0.0000; Wilson95 [0.0, 0.00038399837067659573])|
|joint_alternative|[0.10999999999999999, 0.2, 0.22499999999999998]|9895/10000|9895/10000 (0.9895; Wilson95 [0.9873057978310227, 0.991318267764085])|131/10000 (0.0131; Wilson95 [0.011051026492993674, 0.015522911120371194])|

## Interpretation

The boundary-null panel has comparator 0 exactly at the 0.05 threshold; the other comparisons are safely above it. The joint alternative moves comparator 0 to 0.11 while retaining the other two means. The random target interval is narrowly centered on `m*=1.55` when covered and shifts to `[1.8,1.9]` on a miss. Its conditional miss rates depend on the first comparator's first score state but average to exactly 1%.

For the IUT, the fixed truth `m*` is a parameter. Under a composite null, at least one predeclared comparator `j0` has score at `m*` no greater than 0.05. On the event that the anchor interval covers `m*`, joint release implies that the fixed `(j0,m*)` pointwise test rejected. This bounds false joint release by `alpha_score`; anchor noncoverage adds `alpha_anchor`. The target-set selection may depend on the score path. The IUT does not make the individual lower bounds simultaneous over all `m` and must not be reported as a confidence band.

The six-endpoint method preserves its stronger whole-domain simultaneous-LCB meaning and pays the family-size cost. The two outputs answer different questions. The plot reports both release fractions with 95% Wilson intervals and complete planned denominators.

## Text flow

`fixed comparison maps + one scored path -> random marginally covering A* -> two pointwise LCBs per comparator (family=1) -> affine minimum on A* -> all three exceed .05? -> joint pass/abstain`

`same path -> six endpoint simultaneous family -> whole-domain LCB curves -> target-set minimum -> three comparisons pass? -> stronger band-based decision`

Both routes remain conditional on real updater/gap/TV, anchor coverage, prediction support, candidate-blind reference, source authority, and independent review. The production denominator remains zero.
