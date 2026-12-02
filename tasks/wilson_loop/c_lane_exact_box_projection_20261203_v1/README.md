# C lane exact box/projection extrema

For positive corner means `mu_i`, the finite-T Creutz quantity is
`chi(mu)=sum_i s_i log(mu_i)`, with signs `(-,+,+,-)`. The synthetic event
set is the positive box `[[0.24, 0.29], [0.18, 0.25], [0.2, 0.27], [0.17, 0.23]]` intersected with
`g dot mu in [-0.07500000,-0.04500000]`.

The objective gradient is `s_i/mu_i`, never zero. If the projection slab is
inactive at an extremum, every coordinate must therefore be at a box endpoint,
so the extremum is among the feasible box vertices. On an active slab face,
KKT stationarity gives `mu_i=(s_i/g_i) z` for all free coordinates. The
remaining scalar `z` is rational in the exact dyadic inputs when
`sum_free s_i != 0`; when that sum is zero, feasibility requires a balanced
slab remainder and the objective is constant along the free ray. The helper
enumerates all `3^4` lower/upper/free faces and both slab boundaries using
`Fraction`, then outward-encloses candidate logarithms with `mpmath.iv`.

The exact direct interval is
`[-0.12188982,0.02095816]` (width
`0.14284798`), compared with the old log-box plus
Taylor-projection intersection width `0.17550849`.
The `9^4` dense-grid cross-check found
`441` feasible grid points; all grid objectives lie inside
the interval. Empty-slab and nonpositive-mean negative controls return
`ABSTAIN_EMPTY_BOX_PROJECTION_INTERSECTION` and `ABSTAIN_NONPOSITIVE_MEAN_LCB`.

![Exact box/projection interval versus Taylor route](exact_projection_vs_taylor.png)

Text flow: `same-path four mean boxes + g projection interval -> active-face
extremizers -> exact rational feasibility + outward logs -> compare Taylor
intersection -> preserve six-event alpha and MBB primary`. This calculation
does not create statistical coverage. The result remains a shadow reducer;
without real same-path source, dependence and coverage receipts, C remains
`NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.
