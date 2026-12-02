# C-lane canonical-transfer reader (2026-12-02)

## What changed

The production snapshot wrapper now requires the canonical v4 interval summary. It captures and verifies the same transaction's manifest, loop NPZ, loop map, review receipt, and summary bytes, and it requires the full eight-entry C evidence source map before the evidence gate can run. The v2 reader remains available only to the archive transaction bridge as a diagnostic route.

The v4 summary nests a finite-precision declaration bound to the SHA-256 values of the captured manifest, loop measurement, loop map, and reviewer receipt. The declaration also names the selected kernel, the current reader and analyzer source hashes, the exact stored-dyadic mean enclosure, the sign-classification policy, the invalid-slot quantile-completion rule, and separate uniform bounds for factor, loop, and analysis arithmetic. Hash matching checks byte identity; it does not prove that a claimed bound is true or that a reviewer is independent.

## Conditional propagation

For each stored link factor `M`, the declaration must support

```text
||M†M - I||_2 <= epsilon < 1
|arg det(M)| <= theta <= pi
||Q_SU3 - U_canonical||_2 <= delta
```

The helper uses the auditable loose bound `||M - U_canonical||_2 <= epsilon + theta/3 + delta`. For a rectangle with `n` factors, it propagates a telescoping product bound `(1 + d)^n - 1`, adds the separately declared loop arithmetic error, and rounds positive binary64 operations upward. This gives one pointwise loop envelope `eta_c`. The error bound is expected to hold uniformly over factor position, configuration, orientation, and all four corners; that uniformity is an externally reviewed assumption, not something inferable from this reader.

For each corner and bootstrap index row, the analyzer converts stored binary64 samples to exact dyadic integers, sums them exactly, and outward-rounds the exact mean to binary64 endpoints. It then expands that enclosure by `eta_c` using exact rational arithmetic. A draw is definite-valid only if every canonical lower endpoint is positive, definite-invalid if any upper endpoint is nonpositive, and otherwise sign-ambiguous. The production route abstains if any point or draw is ambiguous. This prevents cancellation in `numpy.mean` from turning an exact zero into a positive logarithm argument, and prevents an exact positive residual from disappearing to zero.

For each positive canonical mean box `[mu_c^-,mu_c^+]`, the reader applies monotonicity of

```text
chi = -log(W36) - log(W25) + log(W35) + log(W26)
```

to each paired bootstrap draw. In particular,

```text
chi_lower = -log(mu36^+) - log(mu25^+)
            +log(mu35^-) +log(mu26^-) - eta_analysis
chi_upper = -log(mu36^-) - log(mu25^-)
            +log(mu35^+) +log(mu26^+) + eta_analysis
```

The lower and upper draw arrays use the same circular-block indices as the four loop means. Linear empirical quantiles retain all planned draws: invalid slots are completed as `-infinity` for lower endpoints and `+infinity` for upper endpoints, with exact-rational interpolation and outward binary64 conversion. Quantiles are computed at each `L={2,5,10}`, then the outer hull is reported. This is a deterministic transfer of the declared numerical envelope through the selected estimator. It does **not** establish bootstrap coverage, Markov-chain assumptions, finite-`T` ground-state accuracy, or a physical score.

## Data flow

```mermaid
flowchart LR
  A[One captured snapshot: manifest + loops + loop map + review + v4 summary] --> B[Verify byte hashes, source map, open calibration split and semantic axes]
  B --> C[Validate finite-precision declaration and current source hashes]
  C --> D[Propagate link error to each rectangle and check SU(3) trace support]
  D --> E[Exact dyadic mean enclosures + canonical error expansion]
  E --> F[Classify definite-valid / definite-invalid / ambiguous]
  F --> G[Ambiguous point or draw? -> abstain]
  F --> H[Reuse paired MBB indices; worst-complete all planned quantile slots]
  H --> I[Apply signed-log monotonicity and form endpoint hull]
  I --> J[Compare v4 summary and pass same snapshot to draft gate]
```

The v3 fixture used five directly consumed source files and planned/valid/failed/abstained `5/5/0/0`; the v4 reader keeps the same outer eight-role C source gate and records draw-level valid/definite-invalid/ambiguous counts. These denominators come from synthetic tests, not measurements. Regressions include exact-zero cancellation (`numpy.mean` returned `2^-57` for an exact mean of zero), exact-positive cancellation (`numpy.mean` returned zero), positive/negative/ambiguous boxes, endpoint vertex enumeration, full planned-draw quantile completion, and strict receipt/summary schema checks. The focused C/helper/evidence-adapter set passed **66 tests** after this change. No production Wilson inputs, sealed split, GPU, or QUDA were read or run.

## Remaining inputs

- A producer-side uniform Gram defect and determinant-phase bound for the actual saved canonical stout factors.
- An independently reviewed bound from the auxiliary polar SU(3) factor to the declared canonical stout output.
- Per-corner loop arithmetic bounds and an independently reviewed analysis-path bound for logarithms, quantiles, hull formation, and interval arithmetic; exact dyadic mean formation is now enclosed in software but still needs source/reviewer binding.
- Review evidence with actual independent reviewer identity/scope; the reader can only bind its supplied bytes.
- Independent dependence and coverage evidence for the paired block bootstrap or an alternative calibrated inference procedure.

Until these are real, reviewable inputs, the result remains software-only. The lane stays `NOT_READY/UNCERTIFIED`, and `physical_score=null`.
