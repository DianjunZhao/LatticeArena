# Continuous-rho TV-grid diagnostic

The model is a stationary two-state Markov chain with mean `theta` and
persistence `rho`. If two transition rows use the same stationary initial
law, their total variation distance is at most
`c |rho-rho_j|`, where `c=(1+|theta|)/2`. Sequential maximal coupling gives
the length-`n` path bound `d=1-(1-c h)^(n-1)` for nearest grid radius `h`.

At every frozen rho knot, invert the equal-tail count test at
`alpha_grid=alpha-d`, then take the interval hull. Under the declared model,
the nearest knot interval misses the true theta with probability at most
`alpha_grid+d=alpha`; the hull cannot be narrower. If `d>=alpha` or the
required grid exceeds the configured knot budget, this implementation returns
`[-1,1]` with an explicit abstention status.

The off-grid `rho=0.37` toy uses `n=8` and `alpha=0.1`. Exact
count-law coverage is `1.0000` for the TV hull and
`0.9856` when rho is known. Weighted median interval widths are
`1.9024` and
`1.3898`. The
toy demonstrates the width cost and off-grid mechanism only; endpoint
inversion is float64 without outward rounding.

![Continuous rho TV grid coverage and width tradeoff](continuous_rho_tv_tradeoff.png)

The right-panel resource screen uses the Pion per-cell `alpha=0.04/3` and a
512-knot limit. The `n=64` configuration therefore abstains instead of
pretending the naive dense grid is practical. A production-scale method needs
an exact polynomial/Bernstein supremum or another proved continuous-rho
envelope. No physical chain dependence law is authenticated here: Pion remains
`NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.
