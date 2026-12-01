# INVALIDATED: spatial stout and finite-T Creutz public diagnostic

> **This v1 report is invalid and is retained only as an audit trail.** On 2026-12-01 an independent nested-coordinate staple calculation showed that `spatial_stout_cpu.py` used `1+mu`/`1+nu` as the shift axes after indexing out the direction dimension. That displaced spatial axes and changed the stout kernel. The previous gauge-covariance check had the same offset and was not an independent axis check. Do not use any v1 stout loop values or infer a smearing effect from them. The corrected implementation, independent path reference, and rerun are in [`spatial_stout_public_diagnostic_20261201_v2`](../spatial_stout_public_diagnostic_20261201_v2/README.md).

**This is a CPU kernel/geometry development diagnostic, not a C-lane measurement.** It evaluates three topology-selected public `16^3×32` gauge-only files. Each file contributes one single-configuration result; no ensemble error bar or chain inference is reported.

![Spatial-stout Wilson-loop and Creutz diagnostics](spatial_stout_creutz_development.png)

|Config|ID / Q|Identity χ(2,5)|Stout χ(2,5)|Stout−identity|Direct path max ΔTr/3|After step 5 max Gram residual|After step 5 max determinant residual|
|---|---:|---:|---:|---:|---:|---:|---:|
|Q0|282 / 0|0.227018789|0.474579923|+0.247561134|2.618e-16|3.113e-08|1.563e-08|
|Q2|472 / 2|0.308248260|0.689361731|+0.381113471|2.464e-16|3.113e-08|1.563e-08|
|Q8|591 / 8|0.048481590|0.253829057|+0.205347466|2.861e-16|3.113e-08|1.563e-08|

## Kernel convention

The implementation follows Morningstar–Peardon analytic stout smearing. For each spatial direction `mu`, it sums both forward and backward staples over the other two spatial directions, with weight `rho=.10` on each staple; it forms `Omega=C_mu U_mu^dagger`, projects the anti-Hermitian difference to a traceless Hermitian `Q_mu`, and updates `U_mu <- exp(iQ_mu) U_mu` simultaneously across spatial directions. There are five full-field steps. Temporal weights are zero and temporal links stay unsmeared. Matrix exponentials are evaluated through a Hermitian eigendecomposition. The defining equations and three-dimensional choice are in [Morningstar and Peardon, Phys. Rev. D 69, 054501 (2004)](https://arxiv.org/abs/hep-lat/0311018), Eqs. (1)-(5).

The tensor axes are `(direction,x,y,z,t,color,color)`. Periodic rolls are used for the staple and rectangle translations. `W(R,T)` uses stout spatial sides at the two temporal endpoints, unsmeared temporal sides, and averages `ReTr/3` over three spatial orientations and all `16^3×32` starts. The finite-T observable is `chi(2,5)=-log W36-log W25+log W35+log W26`; all four mean loops must be positive.

## Checks and reading the figure

Before reading configurations, the CPU candidate checks that the identity field is unchanged, temporal links are copied exactly, and one stout step is gauge covariant on deterministic random SU(3) links on a small periodic lattice. On each public configuration, the unsmeared identity-kernel `chi(2,5)` is compared to the previously audited explicit-path/vectorized result. For the stout kernel, an explicit path walker checks 36 starts/orientations/rectangle shapes per configuration against the vectorized contour. Link unitarity and determinant residuals are summarized after each of the five steps.

Left panel: all four loop means for identity and stout, shown separately for Q0/Q2/Q8. Right panel: each pair of single-configuration `chi(2,5)` values. There are no error bars because these files were selected by topology and do not form an ordered representative Markov chain.

Text flow: `pinned public gauge bytes -> strict reader/hash -> rho=.10 spatial stout x 5 -> four Wbar(R,T) means on each single config -> finite-T chi(2,5) -> stop before ensemble uncertainty or production gate`.

## Boundary and next work

This closes a local development boundary: the selected `spatial_stout_rho0.10_n5` convention can now be exercised on real public link bytes and the finite-T Creutz path can be cross-checked. It does not establish that this CPU implementation matches an independent production kernel byte-for-byte or that the selected files estimate the target ensemble. These files have `Nt=32`, topology-selected IDs, and no representative ordered-chain receipt; the lane contract targets periodic `16^3×16`, Wilson `beta=6`, with the same kernel. C still needs target-ensemble raw IDs, paired four-loop measurements, MBB coverage and the dimensionless 0.02 precision gate. F still needs matched `Nt=16/32` loop matrices, independent positive-spectrum/thermal/mixed-contamination bounds, a positive force-scale lower bound and the frozen error budget. Both lanes remain `NOT_READY/UNCERTIFIED`; `physical_score=null`; sealed inputs remain closed.

Reproduce from the repository root with `python -m tasks.wilson_loop.spatial_stout_public_selected_diagnostic`; output is no-clobber.
