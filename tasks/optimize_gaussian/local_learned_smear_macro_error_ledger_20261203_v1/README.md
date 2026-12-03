# D11 pointwise macro-stage error ledger

Evidence class: deterministic CPU identity-link fixture with exact Fraction operators and exact dyadic representations of the observed binary64 stage vectors.

The run uses the existing 4^3 periodic identity-link Y stencil, three colors, the same seeded nonconstant dyadic controls, and the normalized complex multi-component RHS (seed 20261203) as the preceding normal-range probe. It evaluates fixed Neumann m=4 and Bernstein/Clenshaw d=4 as separate method-specific polynomial targets.

## Error flow

    x -> left G^2 -> xL -> P -> xP -> right G^2 -> final
          deltaL             deltaP                 deltaR

Each delta is the observed binary64 stage output minus the exact Fraction operator applied to that stage's exact dyadic input. The exact, non-overlapping vector identity is

    final - G^2 P G^2 x = G^2 P deltaL + G^2 deltaP + deltaR.

The first figure panel plots the three propagated error vectors and the total residual. The second compares the exact total-vector norm with the triangle envelope from the three propagated-vector norms. The component vectors are summed before taking the total norm; their scalar norms are not treated as additive errors.

![Macro-stage vector residual ledger](macro_error_ledger.png)

## P-stage branch ledger

The P execution order is replayed with the same matrix-free callback and checked byte-for-byte against the production P output. Its exact target is split into R0 D0 R0, the odd shared-root QKQ contribution, R2 D2 R2, and R4 D4 R4. For each branch, the runtime branch vector minus its exact sparse Fraction target is one local branch residual. A fifth residual is the final P output minus the exact sum of the four observed branch vectors, isolating branch-accumulation rounding.

    deltaP = epsilon_R0 + epsilon_odd + epsilon_R2 + epsilon_R4 + epsilon_acc
    G^2 deltaP = G^2 epsilon_R0 + G^2 epsilon_odd + G^2 epsilon_R2
                + G^2 epsilon_R4 + G^2 epsilon_acc

Both equations close component-by-component with exact Fraction arithmetic, including after propagation through the right G^2. Figure 2 shows each propagated vector norm and compares the vector-sum norm with the sum of component norms. The latter is only a triangle envelope; the component vectors are not assumed orthogonal.

![P-stage branch residual ledger](p_branch_error_ledger.png)

Both traced arms make 36 Y calls and match the existing full matrix-free path byte-for-byte. The operator application and decomposition use exact Fraction arithmetic; recorded runtime outputs are converted from their binary64 real/imaginary components to exact dyadic rationals. This is a pointwise fixture, not a uniform error certificate.

## Limits and next boundary

The branch residuals still group their internal Y callbacks, root recurrence, local D_i operations, and K construction; branch accumulation is now isolated. Thus this closes the macro and branch overlap boundaries, but not the primitive Y/U/Z/root-operation DAG or an outward runtime receipt. The plot compares arithmetic residuals against each arm's own exact polynomial target, so it does not rank approximation quality. No production SU(3) source, GPU/MPI path, physical risk, trained-W, or same-budget SLSQP comparison was run. Production remains NOT_READY/UNCERTIFIED, physical_score is null, and sealed inputs remain closed.

Reproduce from the repository root with:

    PYTHONPATH=. python -m tasks.optimize_gaussian.local_learned_smear_macro_error_ledger
    PYTHONPATH=. pytest -q tests/test_optimize_local_learned_smear_macro_error_ledger.py

The runner refuses to overwrite an existing versioned report. See summary.json for exact squared norms, outward 30-decimal norm upper bounds, vector hashes, target hashes, operator-chain hashes, negative controls, and source hashes.
