# Spatial stout independent CPU reference check

**Development check only.** This compares the existing `np.roll` / Hermitian-eigensolver implementation with a separate nested-coordinate implementation using `scipy.linalg.expm`. No gauge configurations, target Wilson measurements, GPU, QUDA, or sealed inputs are read. The task remains `NOT_READY/UNCERTIFIED`; F remains `GROUND_STATE_FORCE_UNCERTIFIED` and `physical_score=null`.

## Frozen numerical setup

- Lattice: periodic `2×3×2×2` in `(x,y,z,t)`, all link matrices `SU(3)`.
- Field seed: `20261201`; spatial stout weight `rho=0.1`; `5` simultaneous steps.
- Spatial directions only are updated; time links are copied unchanged.
- Candidate: vectorized staple shifts with `np.roll`, `Q` Hermitian eigendecomposition for `exp(iQ)`.
- Reference: explicit coordinate lookup for every staple leg, `scipy.linalg.expm(iQ)`.
- Acceptance tolerance: `5e-12` for max link Frobenius and matrix-entry difference, Gram residual, and determinant residual.
- Runtime SciPy: `1.18.0`; repository requirement pin: `scipy==1.18.1`.

The implemented staple and update convention follows Morningstar and Peardon, Eqs. (1)–(3):

```text
C_mu(x) = sum_{nu != mu} rho_mu,nu [ U_nu(x) U_mu(x+nu) U_nu†(x+mu)
                                   + U_nu†(x-nu) U_mu(x-nu) U_nu(x-nu+mu) ]
Omega_mu = C_mu U_mu†
Q_mu = i/2 (Omega_mu†-Omega_mu) - i/(2N) Tr(Omega_mu†-Omega_mu)
U_mu' = exp(i Q_mu) U_mu
```

Source: [Morningstar & Peardon, *Analytic Smearing of SU(3) Link Variables in Lattice QCD*, arXiv:hep-lat/0311018](https://arxiv.org/abs/hep-lat/0311018).

## Result

Across the five consecutive updates, maximum candidate/reference link Frobenius difference was `3.481215e-15`; maximum matrix-entry difference was `2.363628e-15`. The reference kept temporal links fixed with maximum change `0.0e+00`. Its worst spatial Gram and determinant residuals were `1.515263e-15` and `1.345970e-15`. Per-step denominator: `5/5/0/0` (planned/valid/failed/abstained).

![Stepwise comparison of the two stout implementations](independent_expm_crosscheck.png)

## Boundary and next action

This is stronger than a staple-only comparison because it independently recomputes both staple paths and the matrix exponential through five nonlinear steps. It remains a second CPU implementation of the same formula, not a production-kernel receipt. The next C-lane action is to compare the exact production/exporter kernel, ordered link convention, and update schedule against this reference on a small authorized source snapshot; only then bind a target `Nt=16` ordered chain and run the frozen MBB/coverage/precision procedure. F remains separate and needs matched `Nt=16/32` correlation matrices, reviewed q/h/x contamination bounds, positive force lower bound, and the frozen error budget. Topology-selected `Nt=32` public configurations and this synthetic patch cannot supply those inputs.

Reproduce from repository root:

```bash
python -m tasks.wilson_loop.spatial_stout_expm_reference_diagnostic \
  --output tasks/wilson_loop/spatial_stout_expm_reference_20261201_v1
```

The source snapshots (including the dependency pin), protocol, step-level CSV, summary, plot, and SHA-256 artifact manifest are included in this directory.
