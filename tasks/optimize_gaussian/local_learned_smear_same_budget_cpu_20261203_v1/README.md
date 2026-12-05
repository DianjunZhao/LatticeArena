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

The figure reports training and held-out operator-mimic loss. Callback counts,
parameter counts, setup/solve/total time, and held-out configuration variation
are in `summary.json` and `arm_results.csv`.

![Learned local smear vs global SLSQP](learned_vs_global_slsqp.png)

Text flow: `fixed in-family local teacher -> generated train/held-out links ->
same P_U operator-mimic objective -> local SLSQP and global SLSQP with 160-call
caps + fixed Chebyshev control -> held-out loss/cost comparison -> synthetic
expressivity result only`.

If local controls beat the global curve here, the valid inference is limited:
a local gauge-invariant function class can represent a feature-correlated
target that a single global spectral curve cannot match. This does not show
that the physical D04 objective has such a target, that it survives sampling,
or that it beats the frozen D06 SLSQP/Chebyshev arms under bounded block-risk.
The teacher and held-out generator are both synthetic, and the local arm has
twice as many fitted parameters. Production comparison still needs the frozen
D04 reference, paired macroblocks, full D06 call/cost receipts, independent
coverage review, source-bound SU(3) links, and authorized GPU execution.
