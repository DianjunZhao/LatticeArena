# Canonical CPU Y stencil: subnormal-domain residual

**Evidence class:** deterministic identity-link CPU development fixture.

The run scans a one-hot `complex128` RHS with amplitudes `2^e`, `e=-1074,...,-1010`, through the existing periodic identity-link stencil `Y=(K+5I)/12`. Each returned component is compared with an exact `Fraction` application of the seven-entry periodic Y column. The saved `summary.json` binds the runner, reference implementation, kernel, and test by SHA-256.

## What the figure shows

Left: pointwise Euclidean residual divided by the input norm across the subnormal-to-normal range. The red X marks the exact quantization floor for the smallest-subnormal point. Right: for that point the exact output has center coefficient `1/2` and six neighbor coefficients `1/12`, all measured in units of the smallest subnormal `eta`; the float64 output is shown from the actual stencil execution.

![Pointwise Y residual through the binary64 subnormal range](subnormal_residual_domain.png)

The full-smear probe sends both the minimum-subnormal one-hot RHS and a seeded, normalized complex multi-component RHS through each actual matrix-free fixed-Neumann and degree-4 Bernstein `G^2 P G^2` implementation. Each reference is the corresponding exact rational polynomial matrix, so implementation residual remains separate from root-approximation bias. Each case uses 36 Y actions, four G actions and the same nonconstant dyadic controls. The report records each Y callback, each G action, and four G term views against exact Fraction references. G residuals include nested Y effects, and the G component views overlap; these norms must not be added. The right figure compares full residual, largest single Y/G residual, and relative exact-target error for both RHS classes on a logarithmic scale so normal-range rounding remains visible.

![Pointwise full-smear residual for tiny and normal complex RHS](full_smear_pointwise_residual.png)

## Interpretation

For `x=eta e_0`, exact rational arithmetic gives `Yx/eta = (1/2,1/12,...,1/12)` on seven sites. No binary64 output can represent these components more closely than squared error `7/24 * ||x||_2^2`: the center is halfway between 0 and eta, and each neighbor is closer to 0 than to eta. The runtime probe attains this floor on the current host. This excludes a small scale-free residual proportional to `||x||` over the entire binary64 input domain for this output format. It does not exclude a restricted dynamic-range contract or an input-specific absolute residual receipt.

For the minimum-subnormal RHS, the term trace localizes the first `G=2/5 I+6/5Y` call. The first Y and G action are the only nonzero action residuals; later inputs are zero. The first G has `2/5*x` term residual `0.4000000 ||x||`, `6/5*Y(x)` term residual `0.6480741 ||x||`, zero local scale residual conditional on the rounded Y output, zero addition residual, and full residual `1.0295630 ||x||`. These residual vectors interfere, so their scalar norms must not be added; the full-G row checks their combined action. For the normal complex RHS, later Y and G actions receive nonzero inputs and expose ordinary rounding through the outside sandwich; the recorded local residual maxima are development observations, not outward certificates. Both are pointwise CPU fixtures, not uniform bounds.

## Reproduction

From the repository root run:

```sh
python -m tasks.optimize_gaussian.local_learned_smear_subnormal_domain_diagnostic
PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_subnormal_domain.py
PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_pointwise_error_budget.py
```

The diagnostic refuses to overwrite an existing versioned report.

## Limits and next action

This does not measure a gauge ensemble or GPU/MPI rounding, or a physical risk. A full-domain uniform operator residual reader should therefore remain fail-closed. The measured Y residual is converted from exact squared error to a rational outward L2 bound, then passed to a one-stage `pointwise_named_rhs` composer; the two full smear arms are each measured end-to-end against their own exact polynomial target and composed under `||G^2 P G^2||<=4096/625`. The composer applies `e_next <= ||A|| e + rho`, checks ordered stage rows and SHA-256 syntax, and never emits a uniform certificate. The Y/G/component traces localize the initial tiny-RHS loss, while the normal complex RHS activates the full chain. However, internal `D_i`, `K/P`, root recurrence and final reduction are not individually instrumented. Continue with a non-overlapping vector error ledger with outward reference arithmetic, including dependency/DAG handling for shared Y calls, or separately prove a restricted dynamic-range contract plus absolute underflow terms.
