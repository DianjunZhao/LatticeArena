# Pion continuous-rho `n=64` resource profile

**Synthetic model diagnostic only.** The run uses the stationary two-state refresh model with `theta=1/5`, `rho in [0,9/10]`, and the existing per-risk-cell `alpha=0.04/3`. It reads no gauge, propagator, PP/A4P, validation, or sealed bytes; `physical_score=null`.

## What was measured

- One exact refresh-mask dynamic program produced degree-63 Bernstein coefficient vectors for all 65 positive-count values `K=0..64` in `5.383 s`. Every coefficient sums to one across counts. The coefficientwise Bernstein hull width for each lower and upper count tail is in `all_k_supremum_hulls.csv` and the left panel.
- Full continuous-rho root inversion was measured only for the central count `K=32`: status `CONDITIONAL_CONTINUOUS_RHO_BERNSTEIN_INTERVAL`, interval `[-0.9375, 0.9375]`, width `1.875000`, `15.733 s`, `[10, 10]` tail-bound calls, and `[0, 0]` subdivisions across the two roots. Its declared budgets are 32 theta iterations and 64 rho subdivisions per tail call.
- The TV-grid method at the same `n`, `K`, `rho` interval and alpha requires `4240` knots versus its cap of `512`; it returns `ABSTAIN_GRID_BUDGET` and the full `[-1,1]` interval. Thus its width is 2.0 on this resource cap. It is a distinct conservative route, not a failed physical measurement.

The middle panel contrasts the all-K coefficient pass with one K interval inversion. The right panel compares the returned central-K widths. The all-K pass profiles count-tail polynomial construction and no-split supremum hulls; it does **not** claim that 65 root inversions completed. That distinction is deliberate: the expensive part is repeated bound/root work, not just generating the count law.

## Reproducibility and limits

The runner saves all 65 threshold hulls, one summary, the figure, source hashes and artifact hashes. `process_peak_rss_raw` uses the host `resource.ru_maxrss` convention (bytes on macOS, KiB on Linux); `tracemalloc_peak_bytes` covers Python allocations during the all-K dynamic program. The exact result remains conditional on the declared stationary refresh model and continuous-rho interval. It does not establish actual chain persistence, block independence, coverage for the physical data, or performance of the full 65-interval job.

For repository review, the exported CSV line endings were normalized from CRLF to LF; numeric fields are unchanged and the artifact hash manifest was refreshed.

Text flow: `fixed synthetic refresh model -> one exact all-count Bernstein DP -> all 65 no-split tail hulls -> K=32 full interval inversion -> TV-grid 512-knot resource gate -> compare width/cost, keep physical gate abstained`.
