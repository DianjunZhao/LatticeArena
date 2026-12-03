# Canonical identity-link Y stencil primitive DAG

This diagnostic expands the previously atomic Y callback for one named CPU normal RHS on the existing periodic identity-link fixture. It follows the arithmetic order in the repository's `kernels.apply_kernel` and `_matrix_free_y`, then compares both paths byte-for-byte on this fixture. This is a source-level CPU replay, not production-device evidence.

![Propagated primitive Y residuals](y_stencil_primitives.png)

The bars are exact-dyadic L2 norms of each primitive's local residual after propagation through all later exact rational maps; the final red bar is the full residual against the exact sparse Y operator. Counts above bars give source primitive nodes. Periodic shifts are exact permutations. Identity links reduce each forward/backward color matrix product to a hashed identity map; a/b coefficient fields are all ones and therefore exact identity multipliers. The trace then follows the source order of six direction contributions, multiplication by `5I`, addition, and division by 12. The named input is not merged with the `5I` scaling node in the plotted categories.

The trace contains `28` rows including the input; it records `6` field shifts, `6` identity-link matmuls, `6` coefficient products and `6` ordered additions. End-to-end residual upper bound is `1236997533013/25000000000000000000000000000` and exact propagated-vector closure remainder squared is `0/1`. Missing-final-stage, reordered-row and mutated-operator-hash negative controls are all rejected.

Text flow: `named RHS -> periodic field shifts -> identity-link matmuls -> coefficient products -> forward/backward accumulation in source order -> add 5I -> divide 12 -> exact Y target -> propagate each pointwise dyadic residual -> grouped vectors close componentwise`.

This is one RHS, identity SU(3) links, all-one learned coefficients, and after-the-fact exact Fraction accounting of observed float64/complex128 values. It does not provide outward rounding, a general SU(3) stencil trace, uniform operator norm, GPU/MPI receipt, dynamic-range guarantee, or conversion to bounded block-risk units. Production status remains `NOT_READY/UNCERTIFIED`; `physical_score=null`.
