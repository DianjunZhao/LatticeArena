# Pion continuous-mass natural vs Taylor2 enclosure

**Synthetic deterministic diagnostic only.** This compares two outward enclosures for the same noiseless amplitude-fit departure ratio over the same continuous mass domain. It is not `statistics.risk()` and it does not change the v1 evaluator.

![Natural vs Taylor2 mass interval comparison](mass_interval_method_comparison.png)

The second-order form keeps one common mass variable through the periodic shape, late-time amplitude fit, and early-time residuals. For each subinterval it bounds `D(m)` by `D(m0) + D'(m0)(m-m0) + 0.5 D''(I)(m-m0)^2`, intersects this with the existing natural interval, and then forms the positive ratio. `D'(m0)` is evaluated at a point interval; `D''(I)` is propagated as an outward interval jet. All method-specific subcells, including budget leaves and denominator-sign abstentions, are in `mass_cells.csv`.

| Case | Natural full outer? | Natural cells / unresolved | Taylor2 full outer? | Taylor2 cells / unresolved |
|---|---|---:|---|---:|
| `inside_positive_excited` | False | 1023 / 8 | False | 1024 / 9 |
| `boundary_positive_excited` | False | 1023 / 15 | False | 1024 / 8 |
| `outside_positive_excited` | True | 1024 / 2 | True | 264 / 0 |
| `signed_cancellation` | True | 91 / 0 | True | 33 / 0 |

Scenario denominator: `8/4/4/0` planned/valid/failed/abstained; every natural and Taylor2 leaf is preserved. The paired comparison has its own fixed cell budget `1024` per case and method and target ratio width `0.05`. A complete outer ratio is reported only if unresolved cells do not contain an unbounded denominator gap; a budget-only leaf retains its own outward ratio.

The Taylor2 remainder is sound only under its explicit positive-denominator checks. `ABSTAIN` is preserved whenever an interval division cannot prove positivity or the cell budget is exhausted. Narrower cells or a smaller reported width do not imply statistical coverage.

Text flow: `same frozen synthetic signals -> common-mass interval jets -> point value/derivative + interval curvature remainder -> intersect natural bounds -> fixed-budget subdivision with full leaf denominator -> graph + CSV + hashes -> physical_score=null`.

No PP/A4P, production, validation, or sealed data was used. The method study does not provide block dependence, simultaneous confidence, anchor/reference coverage, or a physical score; Pion remains `NOT_READY/UNCERTIFIED` and `physical_score=null`.
