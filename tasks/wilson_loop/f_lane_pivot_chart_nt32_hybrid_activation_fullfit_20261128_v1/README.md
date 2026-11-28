# Conditional full-fit check for Nt32 hybrid-chart triggers

**Classification:** post-screen, initializer-selected synthetic feasibility case series; not an independent holdout, coverage study or chart ranking.

![Conditional hybrid chart results](hybrid_activation_fullfit.png)

## Frozen data flow

`verify the activation report artifact hashes -> select every start already flagged fixed-op0 out-of-bounds -> recapture and validate those panels -> rerun matched-Nt32 initializer to reconstruct the same starts -> compare fixed/global-pivot/hybrid on identical covariance and bounds -> retain every planned outcome`.

The selection comprises **10 panels** and **30 starts**, all selected by the previously declared `log|Z0| < -12` chart-bound rule. It is conditional on initializer behavior and reuses the same 24-panel synthetic report; these results are not independent confirmation. The full-fit objective is the finite-`N_t` 2-vacuum × 3-static model with 96 ordered blocks, AR(1) `rho=0.5`, three paired starts, regularized full covariance, analytic chart Jacobians, TRF, `x_scale=jac`, `2000` function-evaluation cap and `67/67` rank validity rule.

| Chart | Planned | Valid | Failed | Abstained | Median valid-fit absolute force error |
|---|---:|---:|---:|---:|---:|
| fixed op0 | 30 | 0 | 0 | 30 | n/a |
| global pivot | 30 | 26 | 4 | 0 | `8.70906e-05` |
| hybrid | 30 | 27 | 3 | 0 | `8.70906e-05` |

**Predeclared gate:** `NO_PRIMARY_PROMOTION`. Reasons: hybrid median valid-fit toy-force error is not no-worse than global pivot. A pass only retains hybrid as a conditional numerical rescue candidate; it does not promote it as the primary chart. Force errors compare against the known toy truth and are not uncertainty intervals.

Initializer reconstruction matched the retained activation amplitudes to a maximum absolute difference of `0`; all three chart encodings preserved the model to a maximum absolute difference of `1.11e-16`. Source-package capture was **30/30**. See `fit_results.csv` for all **90** planned rows, including fixed-chart abstentions, solver statuses, ranks, conditions and fit costs.

No production or sealed data, GPU or QUDA was used. The synthetic exact-zero generator, selected panel set, point errors and small conditional denominator cannot establish physical overlap support, profile coverage, force uncertainty, q/h/x contamination bounds or production behavior. Wilson C finite-`T` Creutz and F ground-state force remain separate; both lanes are `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`.
