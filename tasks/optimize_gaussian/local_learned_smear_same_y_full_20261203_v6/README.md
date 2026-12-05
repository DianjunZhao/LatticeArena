# Noncommuting local-control full-smear CPU comparison

The exact rational reference uses the same periodic canonical `Y` stencil as the root report, on a `4³` identity-link lattice with 3 colors. A deterministic dyadic `D1` has `||[Y,D1]||₂=0.196106>0`; all controls lie in `[0,1]` and `D4=I`. We compare fixed Neumann `Q₄(U)` and degree-4 Bernstein/Clenshaw `p₄(U)` inside the same odd-factorized local operator, preserving `D_i` order.

## Accounting and error decomposition

Each arm uses 8 `Y` actions per root and 32 per full `P`; the four Gaussian `G` applications in `G²PG²` bring the total to 36. This stencil-call count is separate from the 160 objective/gradient evaluation budget. `summary.json` gives, for both `P` and `G²PG²`, (1) exact rational polynomial approximation bias relative to the ideal square-root target and (2) measured binary64 matrix-free basis-shadow residual relative to the exact Fraction polynomial matrix. It also includes a two-RHS residual and seven-run apply-time median.

![Full-smear bias and runtime residual decomposition](full_smear_error_decomposition.png)

The exact periodic identity-link Fourier symbol proves `spec(Y)=[0,1]` and hence `spec(U)=[0,1]`. The ideal square-root target uses a dense Hermitian eigensolver in binary64; its observed endpoint eigenvalues are recorded separately from the analytic interval, and the corresponding U eigenvalues are clipped to that known interval only to evaluate the reference root. This clipping is not treated as a spectral certificate. Polynomial targets and Y/G/control products use exact `Fraction` sparse rows. The full-basis runtime matrix is an observed linearized shadow only. Floating-point execution can be RHS-dependent, so this is not a uniform operator-rounding certificate. The plot separates approximation bias from matrix-free arithmetic discrepancy rather than combining them into a single score.

Text flow: `identity-link periodic Fourier proof of [0,1] -> exact Fraction Y and polynomial targets -> separately record eigensolver endpoint roundoff and reference clipping -> nonconstant dyadic D_i with [Y,D1]≠0 -> binary64 matrix-free P and G²PG² -> approximation bias / runtime residual split -> stop before production or physical inference`.

The positivity argument is termwise (`A D_i A ⪯ A²` and `ΣR_i²=I`), not a Loewner ordering between two weighted smears with noncommuting `D_i`. The root approximation error bounds provide a conditional norm error; they do not predict which full local-control fixture wins. This fixture does not authenticate production SU(3)/layout bytes, bound all floating-point RHS, compare trained-W/SLSQP risk, or close GPU and physical gates. Keep `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed.
