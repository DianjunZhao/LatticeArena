# Learned local smear vs global SLSQP: synthetic operator mimic

**Synthetic CPU expressivity diagnostic only. This is not the D04 pion risk, the D06 bounded block-risk estimand, a QCD measurement, or a physical performance comparison. `physical_score=null`.**

The predeclared teacher is a spatially varying local Bernstein smear whose four
controls are sigmoid functions of local normalized plaquette trace. It is
generated from synthetic `2^3` SU(3) links. Both optimized methods minimize
the same normalized Frobenius mismatch between their dense `P_U` operator and
the teacher over a fixed training panel. The local model fits eight affine
sigmoid parameters; the global SLSQP arm fits four monotone degree-4 Bernstein
controls with `b4=1`. Both stop at 160 objective-callback evaluations. A fixed
degree-4 Chebyshev curve is included as the selected non-trained strong
reference.

The figure has a linear close-up of the two optimized arms and a log-scale panel
including the fixed curve, so the optimized losses remain visible. The local
SLSQP reached its 160-callback cap without convergence; its reported point is
the best evaluated point after a failed fit. Under the frozen failure policy,
that optimizer outcome is failed, even though its descriptive held-out loss is
lower than the converged global SLSQP fit in this one toy run.

Observed means: local best-so-far train/held-out
`0.000430741` / `0.000510017`;
global SLSQP `0.000690902` /
`0.000782912`; fixed degree-4 control
`0.0627811` / `0.0630508`.
The held-out SDs are descriptive configuration variation, not uncertainty
intervals. Callback counts, fit outcome denominators, setup/solve/total time,
and held-out control variation are in `summary.json` and `arm_results.csv`.

![Learned local smear vs global SLSQP](learned_vs_global_slsqp.png)

Text flow: `fixed in-family local teacher -> generated train/held-out links ->
same P_U operator-mimic objective -> local SLSQP and global SLSQP with 160-call
caps + fixed Chebyshev control -> held-out loss/cost comparison -> synthetic
expressivity result only`.

The best-so-far local point has lower descriptive held-out mimic loss here, but
the failed local optimizer means this is not a successful same-budget method
comparison. At most, the toy suggests that the local gauge-invariant function
class can represent a feature-correlated target that one global spectral curve
cannot match as closely. It does not show that the physical D04 objective has
such a target, that it survives sampling, or that a converged local method
beats the frozen D06 SLSQP/Chebyshev arms under bounded block-risk.
The teacher and held-out generator are both synthetic, and the local arm has
twice as many fitted parameters. Production comparison still needs the frozen
D04 reference, paired macroblocks, full D06 call/cost receipts, independent
coverage review, source-bound SU(3) links, and authorized GPU execution.
