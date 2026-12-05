# Canonical CPU Y stencil: subnormal-domain residual

**Evidence class:** deterministic identity-link CPU development fixture.

The run scans a one-hot `complex128` RHS with amplitudes `2^e`, `e=-1074,...,-1010`, through the existing periodic identity-link stencil `Y=(K+5I)/12`. Each returned component is compared with an exact `Fraction` application of the seven-entry periodic Y column. The saved `summary.json` binds the runner, reference implementation, kernel, and test by SHA-256.

## What the figure shows

Left: pointwise Euclidean residual divided by the input norm across the subnormal-to-normal range. The red X marks the exact quantization floor for the smallest-subnormal point. Right: for that point the exact output has center coefficient `1/2` and six neighbor coefficients `1/12`, all measured in units of the smallest subnormal `eta`; the float64 output is shown from the actual stencil execution.

![Pointwise Y residual through the binary64 subnormal range](subnormal_residual_domain.png)

A second probe sends the same minimum-subnormal RHS through each actual matrix-free fixed-Neumann and degree-4 Bernstein `G^2 P G^2` implementation. Its reference is the corresponding exact rational polynomial matrix, so this isolates implementation residual from root-approximation bias. Both arms use 36 Y actions, four G actions and the same nonconstant dyadic controls. The report records each Y callback and each G action against exact Fraction references. G residuals already include their nested Y action, so these two traces are overlapping diagnostics and must not be added together. The right figure compares full residual with the largest single Y/G residual and the final relative output error.

![Pointwise full-smear residual on the minimum-subnormal RHS](full_smear_pointwise_residual.png)

## Interpretation

For `x=eta e_0`, exact rational arithmetic gives `Yx/eta = (1/2,1/12,...,1/12)` on seven sites. No binary64 output can represent these components more closely than squared error `7/24 * ||x||_2^2`: the center is halfway between 0 and eta, and each neighbor is closer to 0 than to eta. The runtime probe attains this floor on the current host. This excludes a small scale-free residual proportional to `||x||` over the entire binary64 input domain for this output format. It does not exclude a restricted dynamic-range contract or an input-specific absolute residual receipt.

## Reproduction

From the repository root run:

```sh
python -m tasks.optimize_gaussian.local_learned_smear_subnormal_domain_diagnostic
PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_subnormal_domain.py
PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_pointwise_error_budget.py
```

The diagnostic refuses to overwrite an existing versioned report.

## Limits and next action

This does not measure a gauge ensemble or GPU/MPI rounding, or a physical risk. A full-domain uniform operator residual reader should therefore remain fail-closed. The measured Y residual is converted from exact squared error to a rational outward L2 bound, then passed to a one-stage `pointwise_named_rhs` composer; the two full smear arms are each measured end-to-end against their own exact polynomial target and composed under `||G^2 P G^2||<=4096/625`. The composer applies `e_next <= ||A|| e + rho`, checks ordered stage rows and SHA-256 syntax, and never emits a uniform certificate. The full smear residual aggregates all primitives, so it does not identify an individual failing stage. Continue by recording per-primitive residuals on this same named RHS with outward reference arithmetic, or separately prove a restricted dynamic-range contract plus absolute underflow terms.
