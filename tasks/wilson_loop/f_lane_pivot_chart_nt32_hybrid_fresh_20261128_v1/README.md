# Fresh matched-Nt32 hybrid chart boundary/control screen

**Classification:** six newly generated open synthetic panels; small numerical method screen, not physical calibration or interval coverage.

![Boundary/control chart comparison](hybrid_fresh_comparison.png)

## Frozen data flow

`protocol and gate frozen -> generate 3 new RNG-seed panels in each of two truth strata -> hash/capture raw matrices, manifest and lane contract -> fit each panel's Nt=32 3-state initializer -> build paired fixed/global-pivot/per-transition-hybrid starts -> run identical full finite-Nt fits -> report every planned outcome and panel-level point error`.

The boundary stratum has exact truth `Z_0(R=2,m=0,n=2)=0`; the control sets only that truth component to `0.05`, safely above the full-fit `exp(-12)` coordinate floor. Both strata use the same other spectrum and overlaps, `N_t={16,32}`, `T=3…7`, 96 ordered blocks, AR(1) `rho=0.5`, and relative matrix noise `0.003`. Seed IDs are paired across strata, with fresh deterministic RNG streams. The matched-`N_t=32` initializer sees only its panel blocks; exact truth is used only for final force-point error.

**Activation diagnostic:** all **12/12** per-radius initializer fits were valid, but the exact-zero truth did **not** put the noisy initializer near the fixed-chart coordinate bound. Its target `|Z_0|` estimates ranged `0.01266–0.04076`, at least about **2.1×10³** times the `6.144×10⁻⁶` floor; the safe-control range was `0.05132–0.09489`. Consequently the hybrid selected zero alternate pivots in all six panels and was exactly the fixed-op0 parameterization for these starts. This run tests an exact-zero *truth* stratum and a control, but it does not exercise the out-of-domain-start rescue mechanism; the earlier one-panel reused boundary screen remains the only observed rescue case.

The chart rules, three starts, full-fit objective, covariance estimator, bounds, solver and validity rule were frozen in `protocol.json` before panel generation. Hybrid keeps op0 when initializer `log|Z_0| >= -12`; otherwise it chooses the largest-magnitude component and keeps that pivot fixed during the optimizer call. The advance rule requires hybrid to be no worse than global pivot in completion and median valid-fit force error in **each** stratum, with no higher max-evaluation failure count.

| Stratum | Chart | Planned | Valid | Failed | Abstained | Median valid-fit force error |
|---|---|---:|---:|---:|---:|---:|
| exact_zero_boundary | fixed op0 | 9 | 6 | 3 | 0 | 0.00023153 |
| exact_zero_boundary | global largest pivot | 9 | 6 | 3 | 0 | 0.000202937 |
| exact_zero_boundary | per-transition hybrid | 9 | 6 | 3 | 0 | 0.00023153 |
| safe_op0_control | fixed op0 | 9 | 7 | 2 | 0 | 0.000246969 |
| safe_op0_control | global largest pivot | 9 | 5 | 4 | 0 | 0.000240275 |
| safe_op0_control | per-transition hybrid | 9 | 7 | 2 | 0 | 0.000246969 |

Advance-gate decision: **FAIL_NO_PRIMARY_PROMOTION**. Completion was no worse than global pivot in either stratum (boundary `6/9` vs `6/9`; control `7/9` vs `5/9`), and hybrid did not have more max-evaluation failures. However, its median valid-fit force error was higher in both strata: boundary `2.3153e-4` vs pivot `2.0294e-4` (about 14% higher); control `2.4697e-4` vs `2.4027e-4` (about 2.8% higher). These small-sample toy differences only apply to this frozen screen. The predeclared gate therefore **fails** and does not promote hybrid as the primary chart. The full-fit failed rows include cap hits and one fixed/hybrid boundary start that terminated with `ftol` but had rank `66/67`; local convergence alone is not the validity rule. See `panel_summary.csv` and `fit_results.csv` for per-panel initializer values, complete planned denominators, status, rank, condition number, force errors, and solver cap outcomes.

This screen is deliberately small and reuses the same toy model family as prior method development while drawing fresh seeds and a distinct op0-safe control truth. It does not establish profile coverage, a physical overlap floor, estimator bias/variance, production conventions, q/h/x contamination bounds, or an absolute force uncertainty. No production or sealed input, GPU or QUDA was used. C finite-`T` Creutz and F ground-state static force remain separate and uncertified; both lanes are `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`.
