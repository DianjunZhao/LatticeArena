# Exact-zero matched-Nt32 hybrid activation audit

**Classification:** 24 fresh synthetic panels; initializer/bounds activation only. No full-fit optimizer was run.

![Hybrid activation frequency](hybrid_activation.png)

## Frozen data flow

`predeclared 12 seed IDs x two noise levels -> scale the same standardized Hermitian AR(1) panel for each seed -> hash/capture raw matrices, manifest and lane contract -> fit Nt=32 per-R three-state initializer -> re-encode all three frozen starts in fixed/global-pivot/hybrid charts -> count target floor hits and out-of-bounds starts only`.

The injected truth has exact `Z_0(R=2,m=0,n=2)=0`. Each seed contributes a paired low-noise (`0.0003`) and reference-noise (`0.003`) panel, each with 96 ordered blocks and AR(1) `rho=0.5`. The initializer reads only the captured `N_t=32`, `T=3…7` matrices. No exact truth enters the initializer or chart choice. The fixed chart bound is `log|Z_0| >= -12` (`6.144e-6`); the `N_t=32` positive overlap floor is `1e-8`.

| Relative noise | Panels | Initializers valid / planned | Target at initializer floor | Fixed starts out of bounds / 36 | Hybrid starts with alternate pivot / 36 | Wilson 95% interval for floor-hit fraction |
|---:|---:|---:|---:|---:|---:|---:|
| 0.0003 | 12 | 24/24 | 5/12 | 18/36 | 18/36 | [`0.193`, `0.680`] |
| 0.003 | 12 | 24/24 | 4/12 | 12/36 | 12/36 | [`0.138`, `0.609`] |

Source capture: **72/72** files; all per-panel data are retained under `source_package/`. The floor-hit Wilson intervals are descriptive Monte Carlo summaries for this chosen toy generator only; they are not physical coverage, a production overlap prior, or an independent-data guarantee. Full fits, profile intervals and force estimates are intentionally absent.

If the `N_t=32` estimates rarely hit their own floor and fixed starts remain within the full-fit bound, the hybrid rescue branch is dormant under this initializer and should not be promoted on the basis of exact-zero truth alone. If out-of-domain starts do appear, this report identifies those seed IDs for a separately frozen paired full-fit study; do not select extra seeds after seeing which ones activate the branch.

No production or sealed input, GPU or QUDA was used. Wilson C finite-`T` Creutz and F ground-state force remain separate and uncertified; both lanes are `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`.

Report-finalization recovery: the first attempt stopped while rendering the plot because it indexed a non-existent CSV field. The 24 panel rows, 48 initializer receipts, 72 start rows and 72 source-capture rows had already been written. This report was regenerated from those retained files; no panel or initializer fit was rerun. See `execution_recovery.json` for the recovery receipt.
