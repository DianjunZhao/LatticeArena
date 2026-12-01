# Public LATTICE2025 topology-selected configs: byte, link and loop diagnostics

**Development diagnostics only.** Three public, topology-selected `16^3 x 32` gauge configurations are byte-verified and inspected. No pickle was executed. They are selected for a machine-learning demonstration, not an ordered representative Markov chain; none of the values below is an ensemble estimate or a Wilson physical score.

## Provenance and format

The files are from [LATTICE2025 commit 032520642d25c3570300168ee6312823b8934550](https://github.com/simon-pfahler/LATTICE2025/blob/032520642d25c3570300168ee6312823b8934550/README.md); its README lists four test configurations (282/Q=0, 472/Q=2, 329/Q=4, 591/Q=8). This report audited Q0/282, Q2/472 and Q8/591; Q4/329 bytes are not included in this run. Zenodo identifies the selected ensemble as quenched Wilson plaquette `beta=6.0`, `16^3 x 32` and labels it as selected for machine-learning purposes ([record 17494830](https://zenodo.org/records/17494830)).

|file|config ID|Q label|SHA-256|Git blob SHA-1|
|---|---:|---:|---|---|
|Q0|282|0|de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9|dc5778fa09672311ec52d11af0b6e66b3b36c29f|
|Q2|472|2|c3bc0ae666947032129bdb4a0904aab263584b3ba5b6a4731f5dbb219f6fc0bd|cdde7db641c7521388a9ededae6bed20aebc0aec|
|Q8|591|8|021f309df6fb14ed9a32bba95ad92a18c697a371aa883542ca9b6c7c8c992470|382b46c0bd024837f5b60437a24af7098ddcfc22|

Each pinned tensor is little-endian complex128 with shape `(4, 16, 16, 16, 32, 3, 3)` and 524,288 link matrices. ZIP members, CRC, pickle opcode/global allow-list, tensor payload lengths and exact pinned file hashes were checked per file. The pickle metadata was inspected using `pickletools`; it was never deserialized or executed.

The pinned [`spectrum.py`](https://github.com/simon-pfahler/LATTICE2025/blob/032520642d25c3570300168ee6312823b8934550/spectrum.py) takes lattice sizes from `U.shape[1:5]`; pinned [`qcd_ml hop.py`](https://github.com/daknuett/qcd_ml/blob/ddad1f7880e2c3eb8a88a46382eb9db1aaf58c62/src/qcd_ml/base/hop.py) uses `U[mu]` and periodic `torch.roll` shifts. Together these support axis order `U[mu,x,y,z,t,color,color]` for this development calculation.

## Link integrity diagnostics

|config|unitarity Frobenius median|p99|max|maximum `|det(U)-1|`|worst `(mu,x,y,z,t)`|
|---|---:|---:|---:|---:|---|
|Q0|2.5886e-12|2.5224e-11|3.1134e-08|1.5629e-08|(1, 3, 14, 12, 10)|
|Q2|4.3337e-12|2.4326e-11|3.1133e-08|1.5628e-08|(1, 3, 14, 12, 10)|
|Q8|5.4267e-12|2.3820e-11|3.1133e-08|1.5627e-08|(1, 3, 14, 12, 10)|

All stored values are finite. The residuals are binary64 summaries, not directed-rounding certificates or an externally reviewed SU(3) tolerance. The per-link residual distributions and periodic plaquette means by plane are shown below.

![Selected configurations: link residuals and periodic plaquettes](link_diagnostics.png)

## Identity-kernel Creutz geometry smoke

Using direction 3 as time, all periodic translations, and three spatial orientations, the unsmeared loop means entering the frozen geometry are:

|config|W25|W26|W35|W36|single-config identity `chi(2,5)`|direct path cross-check|
|---|---:|---:|---:|---:|---:|---:|
|Q0|0.02973153|0.01585257|0.01062453|0.00451439|0.22701879|36/36|
|Q2|0.02992778|0.01626632|0.01096367|0.00437825|0.30824826|36/36|
|Q8|0.02989933|0.01630360|0.01119627|0.00581621|0.04848159|36/36|

For each config, an explicit path walker is compared with the vectorized contour for 36 start/orientation/size cases. This only checks periodic link indexing and the algebraic Creutz stencil. No smearing is applied: selected C uses `spatial_stout_rho0.10_n5`, ensemble means, dependence/coverage calibration and its precision gate. The single-config identity values are not the primary C estimator and do not enter its inference.

![Identity-kernel loops and Creutz values](identity_creutz_smoke.png)

## Task boundaries and next work

- **Wilson C:** the geometry smoke is now source-backed for three selected files, but a stout implementation/source convention and a representative chain with source IDs are still needed. Continue only with audited kernel bytes/update order and compatible ordered ensemble inputs; preserve planned/valid/failed/abstained denominators and calibrate the paired four-loop estimator.
- **Wilson F:** no matched `Nt=16/32` matrices, common spectrum, thermal/mixed contamination receipts, positive force lower bound, or error-budget evidence was created.
- **Optimize D11:** the pinned bytes are used separately for the CPU slice smoke in `tasks/optimize_gaussian/d11_public_config_smoke_20261201_v1/README.md`; its caller cap is not a certified source bound. D04 reference, D06 paired bounded-risk, and trainable-W versus both SLSQP and fixed degree-4 Chebyshev remain open.
- **Pion:** these are gauge-only `Nt=32` files, not frozen `S16T16, kappa=0.14` valence PP/A4P, anchor, or E-reference data.

Reproduce from the repository root with `python -m tasks.wilson_loop.public_selected_config_audit` after placing the three hash-pinned convenience files in `data/wilson/lattice2025_16c32/`. The output path is no-clobber; input files stay outside this report. Source, hashes, denominators and scalar outputs are bound in `protocol.json`, `summary.json` and `artifact_hashes.json`.

All three research tasks remain `NOT_READY/UNCERTIFIED`, `physical_score=null`; sealed inputs remain closed.
