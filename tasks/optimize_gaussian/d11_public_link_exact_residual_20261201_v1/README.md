# D11 exact residual bounds on pinned public links

**Public parser/arithmetic development evidence only.** The three input tensors are topology-selected quenched Wilson `16^3×32` gauge-only configurations. The calculation certifies stored complex128 link components; these are not independent chain blocks and are not the Optimize production source.

![Exact public-link residual diagnostics](public_link_exact_residuals.png)

|Config|links|exact outward ε|worst (mu,t,z,y,x)|min Bernstein b₀|sandwich norm upper|
|---|---:|---:|---|---:|---:|
|Q0|393216|3.113436260e-08|(1, 10, 12, 14, 3)|3.113436284e-08|6.55360031627|
|Q2|393216|3.113335983e-08|(1, 10, 12, 14, 3)|3.113336008e-08|6.55360031626|
|Q8|393216|3.113270482e-08|(1, 10, 12, 14, 3)|3.113270506e-08|6.55360031625|

The reader validates the pinned Q0/Q2/Q8 ZIP payload hashes and metadata without executing pickle. Source axes `(mu,x,y,z,t,color,color)` are transposed into a declared `(mu,t,z,y,x,color,color)` inventory. Every spatial link at every time slice is included; links are processed in chunks and `U†U-I` is evaluated with exact rational arithmetic on the stored binary64 components. A 192-bit dyadic square-root bracket gives an outward Frobenius and induced-norm bound; their minimum upper bound is retained. `max_by_time.csv`, per-configuration worst coordinates, exact fraction endpoints, quantiles, and the complete source/artifact hash records are included.

## Diagnostic reading

Left panel: each point is the exact outward maximum over three spatial directions and all sites at that time slice; the dashed `1e-7` line is only the earlier caller-supplied smoke cap. Right panel: the exact configuration-wide stored-link epsilon is propagated through the existing D11 scalar certificate using the same in-domain controls as the CPU smoke. This checks a scalar mathematical implication for these stored links; it does not certify the floating-point matrix-free application.

Text flow: `pinned public bytes/hash -> allow-listed reader -> exact per-link Gram residuals, full spatial/time denominator -> outward configuration epsilon -> conditional expanded-spectrum / Bernstein guard`. A failure in reader/hash, shape, non-finite value, link count, or outward endpoint aborts report generation.

## Limits and next gates

This closes only the gap between a synthetic 3×3 residual example and exact arithmetic on all stored spatial links in these three public development files. It does not establish ordered Markov sampling, representativeness, determinant-one SU(3) provenance, task-authorized source identity, a D04 E-reference, D06 bounded block-risk coverage, or either requested learned-W comparison. The D11 scalar expansion also does not include finite-precision error from constructing/applying the matrix-free stencil, Clenshaw recurrence, or outer `G²` stages on these links. No GPU/MPI/QUDA, sealed input, or physical score was used. `physical_score=null`; all physical gates remain `NOT_READY/UNCERTIFIED`.

Reproduce with `python -m tasks.optimize_gaussian.d11_public_link_exact_residual_diagnostic`; the output path is no-clobber.
