# D06 score-interval propagation to bounded block risk

This is a deterministic synthetic method diagnostic, with 2,048 paired macroblocks and no gauge, correlator, sealed, or production input. The accepted estimand remains the mean block score `E[X_arm]`, where each block score is the four-time average of `min((q-1)^2,1)`. D06 retains both paired contrasts against same-budget SLSQP and degree-4 Chebyshev, with `r_star=10/9`, plus a positive lower bound for trainable-W risk.

For every contrast, an interval row `[l_c,u_c]` and trainable-W row `[l_W,u_W]` imply the paired observation lower bound `l_c-(10/9)u_W`. Its fixed support is `[-10/9,1]`, with width `19/9`. The denominator uses `l_W` and support `[0,1]`. Three one-sided events each receive `alpha=1/60`; `log(60)<5`, so the implementation uses the conservative radius `width*sqrt(5/(2n))`. The square root is bracketed outward with integer arithmetic. A release requires both contrast lower bounds and the trainable-W denominator lower bound to be positive. The interval reader also accepts the exact `score_interval_rows` payload emitted by `d06_numeric_error_bound.py`.

| score half-width | trainable W LCB | SLSQP contrast LCB | Chebyshev contrast LCB | status |
|---:|---:|---:|---:|---|
| 0 | 0.045061 | 0.027352 | 0.017352 | `D06_INTERVAL_HOEFFDING_PASS_BOTH_EFFECT_THRESHOLDS_ARRAY_ONLY` |
| 0.0025 | 0.042561 | 0.022074 | 0.012074 | `D06_INTERVAL_HOEFFDING_PASS_BOTH_EFFECT_THRESHOLDS_ARRAY_ONLY` |
| 0.005 | 0.040061 | 0.016796 | 0.006796 | `D06_INTERVAL_HOEFFDING_PASS_BOTH_EFFECT_THRESHOLDS_ARRAY_ONLY` |
| 0.0075 | 0.037561 | 0.011519 | 0.001519 | `D06_INTERVAL_HOEFFDING_PASS_BOTH_EFFECT_THRESHOLDS_ARRAY_ONLY` |
| 0.01 | 0.035061 | 0.006241 | -0.003759 | `D06_INTERVAL_HOEFFDING_NO_FAMILYWISE_RELEASE` |
| 0.0125 | 0.032561 | 0.000963 | -0.009037 | `D06_INTERVAL_HOEFFDING_NO_FAMILYWISE_RELEASE` |
| 0.015 | 0.030061 | -0.004315 | -0.014315 | `D06_INTERVAL_HOEFFDING_NO_FAMILYWISE_RELEASE` |
| 0.02 | 0.025061 | -0.014870 | -0.024870 | `D06_INTERVAL_HOEFFDING_NO_FAMILYWISE_RELEASE` |

![D06 lower bounds as per-block numeric score uncertainty grows](score_interval_risk_lcb.png)

Text flow: `C/A/f0 boxes -> q intervals -> clipped score intervals -> paired contrast and denominator boxes -> exact outward Hoeffding bound -> familywise pass, no release, or abstain`. At zero-width score boxes this fixed panel passes; as numerical enclosures widen, contrast LCBs cross zero and release is withheld. This does not compare `epsilon_num` directly with `r_star`; it maps the uncertainty into the chosen D06 contrast and denominator units.

The statistical premise remains independent macroblocks and fixed candidate arms. Numeric score intervals must outwardly contain each true block score; if their coverage is probabilistic, its alpha must be charged in a joint ledger. No source receipt, dependency proof, or numeric input boxes were supplied here. Thus this method can consume future source-bound `C/A/f0` boxes but does not create them. Status remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed data stays closed.
