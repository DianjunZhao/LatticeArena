# D11 degree-4 Clenshaw rounding screen

This report adds a conditional CPU arithmetic bound for the frozen degree-4 Chebyshev smear. It uses three deterministic, small, dense, real-symmetric synthetic operators. Every stored binary64 matrix entry, field component, Bernstein control, and transformed coefficient is interpreted as its exact dyadic rational value.

For the exact stored operator `X` and field `psi`, the floating-point Clenshaw loop is replayed update by update. At each update the code records a local residual `e_k = computed_k - (2 X b_{k+1} - b_{k+2} + a_k psi)` using exact `Fraction` arithmetic on the stored operands. It checks the resulting identity exactly:

```text
computed_output - sum_k a_k T_k(X) psi
  = sum_k T_k(X) e_k + sum_k (a_k_float - a_k_exact) T_k(X) psi
```

Because `X` is exactly symmetric, its spectral norm is bounded by the maximum absolute row sum. For `s=max(1, ||X||_infinity)`, `||T_k(X)||₂ ≤ T_k(s)`. The helper outward-bounds the residual-vector norms and the control-transform contribution, then checks that the resulting bound contains the exact-rational output error. The figure compares this error with its upper bound and separates recurrence residuals from coefficient-transform rounding.

This closes a CPU method boundary for the actual NumPy operations on the captured toy arrays. It does not bound matrix-free `H` construction, link/source completeness, sparse/GPU/MPI arithmetic, an applied production filter, the `G` sandwich, same-budget optimizer performance, or physical risk. No production or sealed inputs were opened. Optimize D11 remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.

Reproduce from the repository root with `python -m tasks.optimize_gaussian.d11_clenshaw_rounding_diagnostic`.

![Observed exact-dyadic Clenshaw error and its propagated upper bound](clenshaw_error_budget.png)
