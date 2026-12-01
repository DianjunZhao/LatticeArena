# D11 full `G²P₄(H)G²` matrix-free CPU rounding screen

![End-to-end Gaussian sandwich error and propagated bound](gaussian_sandwich_rounding.png)

This report closes the next CPU method boundary after the Clenshaw-only and matrix-free `P₄` checks: it audits the complete periodic matrix-free `G² P₄(H) G²` path with the existing public `apply_gaussian_sandwich_cpu`. It uses the same three 2×2×2 synthetic exact-SU(3) link fixtures, complex128 field, and `alpha=0.1`; two Gaussian steps are applied on both sides. The source hashes and complete synthetic inputs are captured in this directory.

All stored link/field components are exact dyadic inputs. For each fixture the exact complex periodic matrix `X=S/6=I+H/6` is assembled from the link stencil, and every link passes exact `U†U=I`. The true Bernstein response is `P₄((X+I)/2)`; monotone controls make it a positive contraction. The exact Gaussian operator is `G=I+6 alpha X`, with `||G||₂≤1+6|alpha|`.

The auditor records the exact residual vector at every pre- and post-G application. It compares the actual central CPU filter output with exact Fraction `P₄(X)` on the stored prefiltered vector. It verifies

```text
z_computed − G^m P₄(X) G^m psi
  = G^m P₄(X) d_pre + G^m d_filter + d_post
```

exactly, then bounds the three stages by `||G||^m (||d_pre||+||d_filter||) + ||d_post||_propagated`. The computed output is also checked bit-for-bit against the public sandwich helper. All three cases pass. Exact output error norm uppers are approximately `4.19e−15`, `3.34e−15`, and `1.61e−15`; corresponding stage-propagated bounds are `1.23e−14`, `9.79e−15`, and `7.26e−15`.

This is an end-to-end arithmetic certificate only for the captured small CPU fixtures. It does not authenticate the production link reader, cover GPU/MPI operation order, establish production link/source coverage, or provide the same-RunSpec SLSQP/Chebyshev/trainable-W comparison. No physical or sealed input was read. D11 remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

Reproduce from the repository root with `python -m tasks.optimize_gaussian.d11_gaussian_sandwich_diagnostic`.
