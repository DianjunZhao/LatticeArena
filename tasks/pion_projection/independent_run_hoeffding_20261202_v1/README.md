# Independent complete-run Hoeffding planning diagnostic

This is a formula/planning artifact, not a production calibration. The calculation assumes mutually independent complete runs and scores in the frozen target-adaptive interval `[-1, M(t)]`. It does not authenticate run identity, independence, anchor coverage, or the common-bias bridge.

At `t=0.5`, `M=0.25`: best-case mean `0.25` needs 63 equal-weight independent runs to put the Hoeffding radius below the `0.20` margin to threshold `0.05`. Adding a hypothetical `0.05` anchor/common-bias subtraction raises that to 112; assuming mean `0.15` with zero bias needs 252. These are conditional scenario counts, not data-derived recommendations.

| target t | M(t) | best-case N | 0.75 M(t) mean N | fixed mean 0.15 N |
|---:|---:|---:|---:|---:|
| 0.00 | 1 | 8 | 14 | 644 |
| 0.25 | 0.5625 | 15 | 29 | 393 |
| 0.50 | 0.25 | 63 | 134 | 252 |
| 0.75 | 0.5625 | 15 | 29 | 393 |
| 1.00 | 1 | 8 | 14 | 644 |

The full `t=0, 0.125, ..., 1` planning grid is in `planning_grid.csv`. `None` means the assumed score mean cannot clear the threshold even as the independent-run count tends to infinity.

Text flow: `complete-run records -> encode each explicit failed block as -1 -> run means weighted by planned block count -> N_eff=1/sum(w_k^2) -> Hoeffding radius -> subtract independent anchor/common-bias bound -> compare with threshold`. Any missing or abstained block is not treated as a failure and makes the calculator abstain.
