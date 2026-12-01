# D11 exact stored-link residual → spectral guard

This diagnostic connects the previous conditional scalar guard to an exact receipt for the stored values of each 3×3 link. For each finite binary floating input, components are promoted exactly to binary64 dyadic rationals. The code forms `R=U†U-I` entry-by-entry using rational arithmetic. It bounds `||R||₂` by the smaller of `||R||F` and `sqrt(||R||₁||R||∞)`, with each algebraic square root enclosed on the 192-bit dyadic grid. The resulting binary64 `epsilon` is rounded upward and passed to the D11 expanded-spectrum certificate.

![Stored-link residuals and their propagated D11 bounds](link_residual_to_guard.png)

|Synthetic stored link|`epsilon` upper|`b₀` floor|sandwich norm upper|
|---|---:|---:|---:|
|identity_exact|0|0|6.553600000000001|
|permutation_exact|0|0|6.553600000000001|
|complex_shear_binary64|0.001001|0.001001249122015936|6.565086981864833|
|diagonal_scale_binary64|0.0009999999999999981|0.001000248625891489|6.56507549966635|


Text flow: `stored matrix components → exact Gram residual → outward spectral-norm cap → scalar H/y interval → Bernstein floor and sandwich norm`. The identity and permutation fixtures have exactly zero residual. The shear and diagonal-scale examples show nonzero residual propagation. Per-link exact rational records, input arrays, code snapshots, hashes, and full denominators are retained in this folder.

This is a synthetic reader-to-bound example. Exact arithmetic establishes a bound for the stored matrix values only. It does not establish that an authorized production source contains those values, that the production inventory is complete, or that links have `det(U)=1`. It also does not bound floating-point errors when constructing `H` or running Clenshaw. Production evidence remains `1/0/0/1`, `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

Reproduce from the repository root with `python -m tasks.optimize_gaussian.d11_link_residual_pipeline_diagnostic`.
