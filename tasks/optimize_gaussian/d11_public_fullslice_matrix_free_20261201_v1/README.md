# D11 exact matrix-free Clenshaw replay on a full public Q0 spatial slice

**Evidence class: public-data CPU arithmetic development.** The reader authenticated the complete pinned Q0 archive bytes (`de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9`) and reported a complex128 tensor with axes `(mu,x,y,z,t,color,color)`. This diagnostic selected all three spatial directions on the complete `16^3` slice `t=10`, permuting only axes to the current candidate layout `(direction,z,y,x,color,color)`. No link was sampled or locally rewrapped.

![Full-slice exact-dyadic Clenshaw error budget](fullslice_clenshaw_error.png)

The selected slice contains **12288/12288** stored spatial links (`planned/valid/failed/abstained = 12288/12288/0/0`). Their exact-dyadic stored-value Gram residual enclosure is `epsilon <= 3.113436260207e-08` (fraction endpoint in `summary.json`), below the CPU consumer's explicit `1.0e-07` cap. That comparison allows the helper call; the cap itself is not an outward-rounded runtime guard.

The full operator has dimension **12288**, exactly Hermitian sparse rows and **221184** nonzero entries. Its maximum absolute row-sum upper bound is `1.71183444235`; the exact rational endpoint is in the summary. A deterministic complex128 RHS (seed `20261203`) and controls `[0.2, 0.4, 0.6, 0.8, 1.0]` run degree-4 Clenshaw. The instrumented candidate output matches `apply_hopping_filter_cpu` bytewise. Exact Fraction replay verifies the recurrence-error identity and contains the exact output difference: `||computed - exact-control target||₂ <= 9.388754e-15`, propagated CPU recurrence/coefficient upper bound `6.465626e-14`. Exact fraction endpoints, per-degree residuals, source snapshots and hashes are saved alongside the figure.

Text flow: `pinned Q0 archive hash -> allow-listed tensor reader -> full t=10 slice / 12288 exact stored-link residuals -> sparse exact periodic X and Hermiticity checks -> NumPy CPU degree-4 Clenshaw -> Fraction local-error identity and norm bound -> stop before physical/production inference`.

## Interpretation and boundary

This closes the local-periodic-patch limitation of the prior 2×2×2 public-byte diagnostic: every spatial site and direction in one selected time slice now participates in the current periodic CPU stencil. The result still does not validate the other 31 slices, an independently authorized production source, determinant-one SU(3), production reader deployment, the outer `G^2` stages, GPU/MPI rounding, a training run, bounded block-risk calibration, or paired trainable-W / same-budget SLSQP / degree-4 Chebyshev costs and scores. The field and controls are arithmetic probes, not a smear-quality objective.

Q0 is a topology-selected, public, quenched gauge-only fixture. Therefore Optimize D04/D06/D11 remain `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed. The graph's decimal labels are for readability; exact rational upper endpoints are authoritative in `summary.json` and `error_budget.csv`.

Reproduce with `python -m tasks.optimize_gaussian.d11_public_fullslice_matrix_free_diagnostic`. Output creation is no-clobber.
