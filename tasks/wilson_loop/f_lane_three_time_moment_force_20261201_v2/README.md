# Wilson F-lane three-time moment interval-arithmetic cross-check

The existing conditional moment-force formula is evaluated twice on the same synthetic two-state spectrum: the original binary64 `nextafter` helper and a new `mpmath.iv` implementation that treats the stored binary64 input endpoints as exact dyadic values and outward-rounds the final binary64 endpoints.

![Binary64 and interval-arithmetic force envelopes](force_interval_binary64_vs_iv.png)

The two-state truth is `0.110`. For all six `q_U` values, the interval route returns a conditional force envelope containing the toy truth; see `method_comparison.csv` and `summary.json` for endpoints, widths and negative controls. Both routes compute the same positive-spectrum inequalities; the new route removes reliance on platform-specific `libm log/sqrt` rounding inside that arithmetic. It does not convert the synthetic ratio boxes into confidence intervals.

Text flow: `stored r/v interval boxes + q_U -> interval moment constraints -> interval x0 -> interval -log(x0) -> interval U0(3)-U0(2) -> arithmetic cross-check only`.

The method still assumes a common positive forward spectral representation, nonnegative energies, positive ground overlap, a correct `q_U`, and estimator-matched finite-`N_t` correction. None is verified by these synthetic fixtures. The physical evidence denominator remains `1/0/0/1`; Wilson F stays `GROUND_STATE_FORCE_UNCERTIFIED`, Wilson C/F stay `NOT_READY/UNCERTIFIED`, and `physical_score=null`.
