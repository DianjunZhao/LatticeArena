# Conditional ellipsoid support for the finite-T Creutz stencil

This CPU-only synthetic diagnostic tests a possible joint-residual receipt. It does not read Wilson loops or sealed data, and it does not establish source identity or simultaneous coverage. The primary C-lane estimand remains the finite-T Creutz estimator; the F lane remains the ground-state static force. Both stay `NOT_READY/UNCERTIFIED` and `physical_score=null`.

For `delta = mu + Q^(1/2) z`, `||z||_2 <= 1`, and `c=(+1,-1,-1,+1)`, the support is `c.mu +/- sqrt(c^T Q c)`. `Q` is an exact rational shape matrix, not a covariance matrix; any confidence radius multiplier must already be included in Q. All 15 principal minors are checked exactly, allowing singular positive-semidefinite shapes. The square root uses an integer-square-root rational bracket, then endpoint conversion is outward.

The isotropic fixture narrows the signed projection relative to the four-cell marginal box. A rank-one common-mode fixture projects to zero because the Creutz stencil annihilates that direction. A point ellipsoid centered outside the marginal projection returns `ABSTAIN_DISJOINT_OBJECTIVE_OUTERS`. Intersecting objective intervals does not prove the underlying sets intersect; the report therefore marks intersection feasibility and coverage as unassessed.

![Conditional ellipsoid support intervals](ellipsoid_support.png)

Text flow: `marginal log bounds -> rational Q -> exact PSD check -> support function -> outward square-root bracket -> objective interval intersection -> conditional result or abstain`. Before a future producer uses this method, its receipt must bind the four loop/source identities, normalization, shape convention, confidence multiplier, simultaneous coverage or alpha allocation, and immutable hash.
