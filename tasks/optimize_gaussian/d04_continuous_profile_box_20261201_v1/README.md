# D04 continuous mass-profile interval-box pilot

This report extends the finite-grid synthetic D04 profile by rigorously enclosing a small number of continuous mass rectangles. It is not a global confidence-set calculation.

![Interval-box lower bounds and local mass exclusion](continuous_profile_box_pilot.png)

The exact stored synthetic Hotelling cutoff is `82.26503678275265`. Rectangles are centered at `(m0,m1)=(0.60,0.90)`; their side widths are `0.01, 0.003, 0.001`. For width `0.001`, the interval lower bound on profiled `Q` is `106.020794403`, above the outward cutoff upper `82.265036783`, so that single rectangle is excluded from the stored ellipsoid. The wider boxes remain unresolved when their perturbation bounds are too loose.

Text flow: `continuous (m0,m1) box -> interval exponentials -> fixed-transform metric and design-column perturbation bounds -> interval center residual -> Q lower bound -> compare with cutoff upper -> exclude one box or retain it unresolved`.

The method does not cover every feasible pair in `m0∈[0,0.8]`, `m1∈[m0+0.08,1.8]`. A finite-grid hull and one excluded local rectangle do not imply a continuous upper endpoint; the report marks the global mass-domain denominator as `planned=null, valid=0, failed=0, abstained=1`. The result is conditional on the fixed known-`R` matrix-normal ellipsoid and the exact model convention; it is not an E-chain reference or physical mass interval.

Next CPU step: improve the enclosure enough for adaptive branch-and-bound over the full triangular mass domain, track every discarded/retained box with hashes, and stop with an explicit unresolved-box count if the node budget is reached. Until all feasible boxes are either excluded or covered by an accepted witness/inner bound, keep the global profile `UNCERTIFIED`.
