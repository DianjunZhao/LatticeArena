# C-lane canonical-transfer reader (2026-12-02)

## What changed

The production snapshot wrapper now requires the canonical v3 interval summary. It captures and verifies the same transaction's manifest, loop NPZ, loop map, review receipt, and summary bytes, and it requires the full eight-entry C evidence source map before the evidence gate can run. The v2 reader remains available only to the archive transaction bridge as a diagnostic route.

The v3 summary nests a finite-precision declaration bound to the SHA-256 values of the captured manifest, loop measurement, loop map, and reviewer receipt. The declaration also names the selected kernel, the current reader and analyzer source hashes, and separate uniform bounds for factor, loop, and analysis arithmetic. Hash matching checks byte identity; it does not prove that a claimed bound is true or that a reviewer is independent.

## Conditional propagation

For each stored link factor `M`, the declaration must support

```text
||M†M - I||_2 <= epsilon < 1
|arg det(M)| <= theta <= pi
||Q_SU3 - U_canonical||_2 <= delta
```

The helper uses the auditable loose bound `||M - U_canonical||_2 <= epsilon + theta/3 + delta`. For a rectangle with `n` factors, it propagates a telescoping product bound `(1 + d)^n - 1`, adds the separately declared loop arithmetic error, and rounds positive binary64 operations upward. This gives one pointwise loop envelope `eta_c`. The error bound is expected to hold uniformly over factor position, configuration, orientation, and all four corners; that uniformity is an externally reviewed assumption, not something inferable from this reader.

For loop means `mu_c`, a canonical mean lies in `[mu_c-eta_c, mu_c+eta_c]`. The reader requires the lower mean bound to be positive and applies monotonicity of

```text
chi = -log(W36) - log(W25) + log(W35) + log(W26)
```

to each paired bootstrap draw. In particular,

```text
chi_lower = -log(mu36+eta36) - log(mu25+eta25)
            +log(mu35-eta35) +log(mu26-eta26) - eta_analysis
chi_upper = -log(mu36-eta36) - log(mu25-eta25)
            +log(mu35+eta35) +log(mu26+eta26) + eta_analysis
```

The lower and upper draw arrays use the same circular-block indices as the four loop means. Their equal-tail quantiles are computed at each `L={2,5,10}`, then the outer hull is reported. This is a deterministic transfer of the declared numerical envelope through the selected estimator. It does **not** establish bootstrap coverage, Markov-chain assumptions, finite-`T` ground-state accuracy, or a physical score.

## Data flow

```mermaid
flowchart LR
  A[One captured snapshot: manifest + loops + loop map + review + v3 summary] --> B[Verify byte hashes, source map, open calibration split and semantic axes]
  B --> C[Validate uniform finite-precision declaration and source hashes]
  C --> D[Propagate link error to each rectangle and check SU(3) trace support]
  D --> E[Build four positive mean boxes]
  E --> F[Reuse paired MBB indices for L=2,5,10]
  F --> G[Apply signed-log monotonicity and form endpoint hull]
  G --> H[Compare all v3 summary values and pass same snapshot to draft gate]
```

Reader denominator: five directly consumed source files, planned/valid/failed/abstained `5/5/0/0` on the positive synthetic fixture. The outer lane gate checks all eight C source roles. That fixture uses test-only bytes and test-only bounds; its source denominators are not measurements. The helper also rejects text and boolean error values before NumPy conversion; a vertex-enumeration test checks the signed-log box endpoints and endpoint quantiles. The full Wilson CPU suite has **443 passed** after adding those regressions; separate support-bound tests have **17 passed**. No production Wilson inputs, sealed split, GPU, or QUDA were read or run.

## Remaining inputs

- A producer-side uniform Gram defect and determinant-phase bound for the actual saved canonical stout factors.
- An independently reviewed bound from the auxiliary polar SU(3) factor to the declared canonical stout output.
- Per-corner loop arithmetic bounds and a bound for the analysis path, including mean formation, logarithms, quantiles, and interval arithmetic.
- Review evidence with actual independent reviewer identity/scope; the reader can only bind its supplied bytes.
- Independent dependence and coverage evidence for the paired block bootstrap or an alternative calibrated inference procedure.

Until these are real, reviewable inputs, the result remains software-only. The lane stays `NOT_READY/UNCERTIFIED`, and `physical_score=null`.
