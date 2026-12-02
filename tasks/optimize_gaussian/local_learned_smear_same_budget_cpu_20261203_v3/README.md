# Learned local smear vs global SLSQP: synthetic operator mimic

**Synthetic CPU expressivity diagnostic only. This is not the D04 pion risk, the D06 bounded block-risk estimand, a QCD measurement, or a physical performance comparison. `physical_score=null`.**

The predeclared teacher is a spatially varying local Bernstein smear whose four
controls are sigmoid functions of local normalized plaquette trace. It is
generated from synthetic `2^3` SU(3) links. Both optimized methods minimize
the same normalized Frobenius mismatch between their dense `P_U` operator and
the teacher over a fixed training panel. The local model fits eight affine
sigmoid parameters on a feature standardized using training rows only; its
analytic derivative propagates through the dense matrix sandwich. The global
SLSQP arm fits four monotone degree-4 Bernstein controls with `b4=1` and uses
finite-difference objective probes. Both obey the same 160-unit budget: local
objective plus analytic-gradient callbacks, or global objective probes. A
fixed degree-4 Chebyshev curve is included as the selected non-trained strong
reference.

The figure shows a linear close-up of the two optimized arms, a log-scale
training/held-out mean comparison including the fixed curve, and a per-configuration
held-out box plot. Both fits
converged in this rerun. Local native `nfev/njev` were
`66/66` and its projected
box-KKT residual was `6.92e-07`; global
native `nfev/njev` were `61/12`
and its projected monotone-polytope residual was
`2.04e-06`. Global finite-difference
probes are charged through `nfev`; `njev` is reported as a solver diagnostic,
not double-counted as extra objective probes. On budget interruption the
OptimizeResult counters are unavailable and are recorded as null, while every
wrapper callback stays counted.

Observed means: local best-so-far train/held-out
`2.81473e-11` / `2.95548e-11`;
global SLSQP `0.000690902` /
`0.000782912`; fixed degree-4 control
`0.0627811` / `0.0630508`.
The held-out SDs and box plots are descriptive configuration variation, not
uncertainty intervals. Objective/gradient call counts, solver-native `nfev/njev`,
projected residuals, fit outcome denominators, setup/solve/inference/total time,
per-configuration held-out losses, and held-out control variation are in
`summary.json` and `arm_results.csv`.

![Learned local smear vs global SLSQP](learned_vs_global_slsqp.png)

Text flow: `fixed in-family local teacher -> training-only feature standardization
-> analytic local matrix gradient / global finite-difference SLSQP under one
160-call ledger -> same P_U objective -> held-out loss + strong fixed Chebyshev
control + nfev/njev/projected-residual checks -> synthetic result only`.

The local fit has lower descriptive held-out mimic loss than global SLSQP in
this toy, and both optimization status and native counters pass the synthetic
contract. This is a successful same-budget operator-mimic mechanism check, not
evidence that learned smear improves D04/D06. It only shows that this local
gauge-invariant function class can represent this feature-correlated synthetic
teacher more closely than one global spectral curve under the stated setup.
It does not establish improvement for the physical objective or under bounded
block-risk.
The teacher and held-out generator are both synthetic, and the local arm has
twice as many fitted parameters. Production comparison still needs the frozen
D04 reference, paired macroblocks, full D06 call/cost receipts, independent
coverage review, source-bound SU(3) links, and authorized GPU execution.
