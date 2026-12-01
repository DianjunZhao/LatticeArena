# D04 divided-difference basis screen on v23 unresolved boxes

For each PP channel, the two original columns `(f(m0), f(m1))` are replaced by `(f(m0), [f(m1)-f(m0)]/(m1-m0))`. For positive mass gap this is an invertible basis change and leaves the fitted column space exactly unchanged. The A4P first column is additionally scaled to `f(m0)/m0`, with its analytic derivative limit at `m0=0`; there the transformed span can be larger than the original rank-deficient span, which is conservative for a residual lower bound. The exponential divided difference is evaluated with the entire `exprel(z)=(exp(z)-1)/z` function and interval endpoint bounds, avoiding cancellation near small mass gaps. Center singular values use the smaller of a Frobenius inverse bound and the induced `sqrt(||G^-1||_1 ||G^-1||_infinity)` bound, both enclosed with directed interval arithmetic.

![Rank gate and full-domain area impact of the divided-difference basis](divided_difference_unresolved_screen.png)

The diagnostic reevaluated all `56` feasible leaves unresolved in v23, with per-leaf input boxes and before/after bounds in `unresolved_leaf_comparison.csv`. Rank was certified on `1/56` boxes; `55` remained rank-abstained; `0` evaluation errors were retained explicitly. The new basis gave a stronger lower bound on `0` boxes and newly excluded `0` boxes with area `0` (`0.000000%` of the complete feasible domain). The frozen threshold for a global replay is `1.0%`; status: **NO_GO_FOR_GLOBAL_BNB**.

Text flow: `v23 unresolved leaves -> exact channel-wise column-space reparameterization -> interval enclosure of divided differences -> certified rank and projector gap -> compare Q lower bound with v23 -> preserve every abstained box -> replay only above the predeclared area threshold`.

This is an arithmetic-method screen on one synthetic known-`R`, matrix-normal region. It does not authenticate D04 inputs, covariance assumptions, finite-sample coverage, an E-reference, or a physical mass interval. Physical status remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.
