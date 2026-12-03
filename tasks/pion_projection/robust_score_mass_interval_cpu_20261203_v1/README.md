# Continuous reference-mass interval stress test

**Synthetic diagnostic only.** The calculation freezes binary64 values of a two-state periodic signal and encloses the noiseless amplitude-fit departure ratio over every reference mass in `0.30..0.60`. It uses 64-digit outward decimal interval arithmetic, adaptive bisection, and retains budget or denominator-sign subboxes.

![Continuous mass interval bounds](continuous_mass_departure_intervals.png)

Each thin teal segment encloses `D(local;m)/D(candidate;m)` over one mass subinterval; the red hatched spans are unresolved regions. The dashed horizontal line is equal departure, and the purple line is the known synthetic ground mass. Black points are separate point-interval checks. An unresolved panel has no global outer ratio reported.

The bounded deterministic component is `D(K;m)=mean_(t=1..4)(C_K(t)/(A_K(m) f(m,t))-1)^2`, with an **unweighted** least-squares amplitude fit over `t=5..8`. This excludes the bootstrap-variance term and covariance weighting in `statistics.risk()`; it is not the released v1 score and does not supply a calibrated confidence interval. Denominators: scenario cases `4/2/0/2` (planned/valid/failed/abstained); every closed and unresolved mass cell is retained in `mass_cells.csv`, while `summary.json` keeps concise per-case summaries.

Text flow: `frozen synthetic two-state signal -> continuous mass interval -> outward amplitude/departure bounds -> bisection with all leaves retained -> unresolved denominator or exhausted budget abstains -> physical_score=null`. The synthetic domain is not a physical confidence set; no PP/A4P, production, validation, or sealed input was accessed, and v1 remains unchanged.
