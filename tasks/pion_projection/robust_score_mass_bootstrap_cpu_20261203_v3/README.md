# Continuous mass enclosure of complete synthetic Pion risk

This CPU diagnostic extends the preceding noiseless departure-only interval to the exact `statistics.risk()` formula: bootstrap sample variance of `q_b(t)` plus mean squared central departure `⟨(q(t)-1)^2⟩`. It uses a fixed synthetic panel, the same bootstrap index matrix for local/candidate arms, fixed bootstrap mass estimates, and frozen arm-specific late-time inverse covariances.

![Complete variance-plus-departure risk profile](complete_risk_mass_profile.png)

The left panel shows every retained cell interval for both methods over the same mass domain; hatched regions are unresolved boxes with no finite ratio interval. The right panel overlays nine direct `statistics.risk()` float64 point ratios and the ratio-one line. Point checks are compared with the 64-digit interval using the explicitly reported maximum absolute distance; this confirms formula alignment within tolerance but is not an outward proof for NumPy arithmetic.

| Method | Status | Leaves | Unresolved cells | Outer risk-ratio interval |
|---|---|---:|---:|---|
| `natural` | `ABSTAIN_UNRESOLVED_SUBBOX` | 511 | 6 | `None` |
| `taylor2` | `ABSTAIN_UNRESOLVED_SUBBOX` | 512 | 5 | `['0.000000168924', '4855143.669682835337']` |

Scenario denominator: `2/1/0/1` planned/valid/failed/abstained. Cell denominator: `1024/1013/0/11` planned/valid/failed/abstained. Every unresolved cell and reason is in `risk_ratio_mass_cells.csv`.

Text flow: `8 fixed synthetic blocks -> 12 paired resamples -> reference-fit bootstrap masses -> complete variance + departure risk from statistics.risk() -> natural and second-order outward interval cells -> float point cross-check -> explicit status denominator`. The reference mass domain is a diagnostic interval only; it was not calibrated as a confidence set.

No physical Pion score is produced. There is no chain-dependence, anchor/reference joint-coverage, source lineage, production GPU, or sealed-data evidence in this artifact. Status remains `NOT_READY/UNCERTIFIED`, `physical_score=null`; no real PP/A4P or gauge/propagator files were read.
