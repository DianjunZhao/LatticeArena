# D11 odd-factorization CPU boundary checks

This run exercises the current generic matrix-free `apply_y` interface on a
seeded, dense Hermitian contraction. Its eigenvalues are
`[0.0, 1e-08, 0.17, 0.73, 0.99999999, 1.0]`; a complex unitary basis makes `Y` non-diagonal in the
site basis, while the local diagonal `D_i` controls therefore do not commute
with it. This is a finite CPU fixture, not the application's canonical
matrix-free lattice stencil.

At degree `32`, the factorized action's dense spectral-norm error against
the exact dense-square-root target is `0.00153896`; the scalar
polynomial bound before recurrence/apply rounding is
`0.265625`.
The unshared Clenshaw baseline error is `0.0308053`. The factorized
operator's observed spectrum is
`[0.20741976, 1]`.
For three simultaneous RHS, the batched result differs from separate columns
by Frobenius norm `8.57e-16`.

The exact endpoint checks give `Y=0 -> P=D0` with Frobenius error
`0` and `Y=I, D4=I -> P=I` with error
`0`. The action count is `144` versus
`1280` Y applications per RHS at this degree.

![D11 edge-spectrum error, contraction and action count](spectral_boundary_and_cost.png)

Text flow: `seeded Hermitian contraction with boundary eigenvalues -> local
noncommuting D_i -> factorized/shared Clenshaw and unshared baseline -> dense
exact-sqrt reference -> batched-RHS and Y=0/I endpoint checks -> count Y calls`.
No canonical production stencil, outward runtime residual, source-bound link
receipt, GPU cost, or D06 risk comparison is included. Keep D11/Optimize
`NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.
