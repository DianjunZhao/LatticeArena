# D11 exact-dyadic error bound on the matrix-free complex CPU path

![Matrix-free Clenshaw error and propagated bound](matrix_free_clenshaw_error.png)

This report extends the dense-real recurrence screen to the existing periodic matrix-free `apply_hopping_filter_cpu` path. Each 2×2×2 spatial lattice has three color components and one right-hand side. The three link fixtures are identity, diagonal SU(3) roots-of-unity phases, and phased determinant-one cyclic permutations; every link is exactly unitary with determinant one by construction. All stored complex128 real and imaginary components and the seeded field are treated as exact dyadic inputs.

The current stencil uses `(z,y,x)` axes and

```text
X psi = (apply_kernel(psi, links, 1) - psi)/6 = S psi/6 = (I + H/6) psi
y = (X + I)/2 = I + H/12
```

The diagnostic independently assembles the exact complex matrix for `X` from the same periodic forward link `U_d(x)` and backward link `U_d(x-d)†`. It checks exact Hermiticity, then bounds `||X||₂` by the induced infinity norm, using exact-rational upper bounds for each complex modulus. During the real CPU call, every actual NumPy update—including the stencil's complex multiply/add rounding—is compared with its exact Fraction update on the same stored operands. The exact local-error identity is verified and the final output norm is enclosed after propagation by `T_k(X)`; the Bernstein-to-Chebyshev coefficient-transform error is included separately. The instrumented output is also compared bit-for-bit with both `_clenshaw_apply` and public `apply_hopping_filter_cpu`.

All three cases pass with operator dimension 24 and `||X||₂≤1` outward bounds. The plotted actual error and its total upper bound are case-specific; the second panel separates stencil/recurrence residuals from coefficient-transform rounding. Full per-step rational residuals, links, field, source snapshots, and hashes are in this report directory.

This is a useful software-arithmetic bridge, but it remains a synthetic 2×2×2 CPU check. It does not authenticate production source bytes, prove production link ordering/completeness, run GPU/MPI kernels, bound the external `G²` application, or compare SLSQP/Chebyshev/trainable-W under a shared RunSpec. No physical data were opened. Optimize D11 remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.

Reproduce from the repository root with `python -m tasks.optimize_gaussian.d11_matrix_free_clenshaw_diagnostic`.
