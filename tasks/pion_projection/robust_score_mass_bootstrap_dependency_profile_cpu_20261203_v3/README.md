# Fixed-panel dependency-pressure profile for complete synthetic Pion risk

![Fixed-panel Taylor2 risk-ratio width and unresolved cells](dependency_pressure.png)

The same deterministic 8-block/3-channel panel, bootstrap index matrix, fitted bootstrap masses, arm-specific late-time covariance, complete `statistics.risk()` estimand, and mass interval `[0.38, 0.42]` are held fixed. Each curve changes only the requested ratio-width tolerance; points change only the maximum subdivision-cell budget. `profile.csv` contains the outer envelope width and equal-risk crossing; `cells.csv` preserves cell-level ranges and budget-unresolved labels.

Text flow: `fixed synthetic panel and bootstrap indices -> fixed complete-risk inputs -> vary only (max_cells, target_ratio_width) -> Taylor2 interval subdivision -> outer width + unresolved-cell count + whether ratio 1 remains possible -> stop/continue decision`. A smaller width target may consume the same or more cell budget; unresolved cells remain visible and are not silently dropped.

| Target width | Max cells | Status | Leaves | Unresolved | Outer ratio | Outer width | Includes 1? |
|---:|---:|---|---:|---:|---|---:|:---:|
| 0.10 | 16 | `ABSTAIN_UNRESOLVED_SUBBOX` | 15 | 4 | `None` | None | None |
| 0.10 | 32 | `ABSTAIN_UNRESOLVED_SUBBOX` | 31 | 4 | `None` | None | None |
| 0.10 | 64 | `ABSTAIN_UNRESOLVED_SUBBOX` | 63 | 4 | `None` | None | None |
| 0.10 | 128 | `ABSTAIN_UNRESOLVED_SUBBOX` | 128 | 4 | `['0.000000168924', '4855143.669682835337']` | 4855143.669682666413 | True |
| 0.10 | 256 | `ABSTAIN_UNRESOLVED_SUBBOX` | 256 | 7 | `['0.000000168924', '4855143.669682835337']` | 4855143.669682666413 | True |
| 0.10 | 512 | `ABSTAIN_UNRESOLVED_SUBBOX` | 512 | 5 | `['0.000000168924', '4855143.669682835337']` | 4855143.669682666413 | True |
| 0.25 | 16 | `ABSTAIN_UNRESOLVED_SUBBOX` | 15 | 4 | `None` | None | None |
| 0.25 | 32 | `ABSTAIN_UNRESOLVED_SUBBOX` | 31 | 2 | `None` | None | None |
| 0.25 | 64 | `ABSTAIN_UNRESOLVED_SUBBOX` | 64 | 7 | `['0.000000168924', '4855143.669682835337']` | 4855143.669682666413 | True |
| 0.25 | 128 | `ABSTAIN_UNRESOLVED_SUBBOX` | 128 | 7 | `['0.000000168924', '4855143.669682835337']` | 4855143.669682666413 | True |
| 0.25 | 256 | `ABSTAIN_UNRESOLVED_SUBBOX` | 256 | 6 | `['0.000000168924', '4855143.669682835337']` | 4855143.669682666413 | True |
| 0.25 | 512 | `CONTINUOUS_INTERVAL_ENCLOSED` | 318 | 0 | `['0.007188589455', '10.644714314587']` | 10.637525725132 | True |
| 0.50 | 16 | `ABSTAIN_UNRESOLVED_SUBBOX` | 15 | 3 | `None` | None | None |
| 0.50 | 32 | `ABSTAIN_UNRESOLVED_SUBBOX` | 32 | 4 | `['0.000000168924', '4855143.669682835337']` | 4855143.669682666413 | True |
| 0.50 | 64 | `ABSTAIN_UNRESOLVED_SUBBOX` | 64 | 7 | `['0.000000168924', '4855143.669682835337']` | 4855143.669682666413 | True |
| 0.50 | 128 | `ABSTAIN_UNRESOLVED_SUBBOX` | 128 | 4 | `['0.000000168924', '4855143.669682835337']` | 4855143.669682666413 | True |
| 0.50 | 256 | `CONTINUOUS_INTERVAL_ENCLOSED` | 172 | 0 | `['0.007188589455', '10.724514365234']` | 10.717325775779 | True |
| 0.50 | 512 | `CONTINUOUS_INTERVAL_ENCLOSED` | 172 | 0 | `['0.007188589455', '10.724514365234']` | 10.717325775779 | True |

Denominator: `18/12/0/6` planned/bounded-outer/failed/abstained settings; `0` settings have a bounded outer interval excluding 1. `summary.json` retains all unresolved mass intervals and the exact panel/index/covariance hashes.

Interpretation: this profile probes numerical dependency and resource pressure in the interval enclosure. It does not narrow the bootstrap sampling distribution, establish calibration, or change the physical conclusion. If all bounded outer ratios still include 1, or additional cells/tighter width stop materially reducing the outer envelope, stop synthetic expansion and prioritize real independent block/anchor/source receipts. Status remains `NOT_READY/UNCERTIFIED`; `physical_score=null`; sealed inputs remain closed.
