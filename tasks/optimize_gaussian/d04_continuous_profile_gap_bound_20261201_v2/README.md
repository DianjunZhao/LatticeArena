# D04 equal-rank projector-gap interval-box comparison

![Local D04 projector-gap comparison](projector_gap_comparison.png)

For the center whitened design `A0` and any design `A=A0+E` in a box, the interval calculation gives `||E||2 <= ||E||F <= delta` and a lower bound `sigma0` on `sigma_min(A0)`. If `delta < sigma0`, Weyl gives `sigma_min(A) >= sigma0-delta`. Then

```text
||(I-P0) P_A||2 <= ||(I-P0) A||2 / sigma_min(A)
                <= ||E||2 / (sigma0-delta)
                <= delta / (sigma0-delta).
```

Both design matrices have eight columns. For equal-rank subspaces, the spectral norm `||P_A-P0||2` equals the largest sine of their principal angles, so the directed gap above also bounds the symmetric projector difference. This proves the `equal_rank_wedin_1x` mode from the emitted interval quantities. The older `legacy_symmetric_2x` path remains the default and reproduces prior reports.

The equal-rank bound excludes a width-0.0015 box with Q_lower=660.230388924 > cutoff_upper=82.265036783; the legacy factor-two bound leaves that same box unresolved.

At width `0.003` both methods remain unresolved; the interval lower bound first crosses the cutoff at width `0.0015` for the new route. The scan covers six rectangles centered at `(m0,m1)=(0.60,0.90)`; local P/V/F/A=`12/12/0/0` mode evaluations. Text flow: `mass rectangle -> interval design perturbation delta -> center sigma_min lower -> equal-rank subspace-gap bound -> lower Q -> compare exact-F cutoff upper -> local exclusion or unresolved`.

![Coarse high-mass tail box cover](coarse_tail_grid.png)

A separate `0.1`-scale cover of `[m0=0.4005,0.8] × [m1=0.4805,1.8]`, dropping only boxes wholly below `m1=m0+0.08`, evaluated `49` coarse rectangles. All `49` remain unresolved under the interval envelope (their lower-Q bounds are zero); `coarse_tail_boxes.csv` records every rectangle. This is not a recursive cover and unresolved boxes are not accepted points. Box-disposition P/V/F/A=`49/0/0/49`.

This is a tighter **local arithmetic bound**, not a completed branch-and-bound over `m0∈[0,.8]`, `m1∈[m0+.08,1.8]`. The whole-domain denominator is planned/valid/failed/abstained=`1/0/0/1`; the continuous upper endpoint remains unresolved. The same synthetic known-`R`, matrix-normal, support, and model premises remain conditional; no E-reference or physical source is present. D04 therefore remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, with sealed inputs closed.
