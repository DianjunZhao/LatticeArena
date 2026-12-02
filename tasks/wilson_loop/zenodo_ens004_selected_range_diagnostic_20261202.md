# Zenodo `ens_004_selected`: bounded Range diagnostic

**Scope.** This is a public-data metadata and byte-layout diagnostic for a possible Wilson F-lane development fixture. It is not a production measurement, source-chain validation, or force result. No sealed inputs were read.

## Sources and direct metadata

- [Zenodo record 17494830](https://zenodo.org/records/17494830) describes a selected quenched ensemble for machine-learning purposes, lists size `16×16×16×32`, `plaquetteGluonAction beta=6.0`, HMC with OMF4 / 20 integration steps / trajectory length 2.0, a 755.0 MB tar, and CC BY 4.0. The [QCDml schema](https://www2.ccs.tsukuba.ac.jp/ILDG/QCDml/Ensemble-1.4.4/document.html) defines `plaquetteGluonAction` as the Wilson plaquette action.
- The [LATTICE2025 reproduction repository](https://github.com/simon-pfahler/LATTICE2025) identifies configurations 282, 472, 329, and 591 as example solves in topological sectors Q=0, 2, 4, and 8. This is evidence of selected development samples, not a trajectory order or statistical sample design.
- Zenodo publishes MD5 `dd7812a832c7b1101195a8210ad2fc9e`; this audit did **not** fetch the full tar and did not verify that digest.

## Bounded archive inspection

HTTP byte-range requests returned `206 Partial Content`. Tar headers expose ten `.pt` members:

```text
config_282.pt  config_329.pt  config_300.pt  config_472.pt  config_180.pt
config_420.pt  config_402.pt  config_399.pt  config_587.pt  config_591.pt
```

Each member has a tar payload size of 75,498,731 bytes; the tar also contains a 973-byte `metadata.yml`. The archive member list supplies ten filenames, but this is not an ordered Markov-chain manifest. `metadata.yml` repeats the geometry/action/updater fields and does not state boundary conditions, trajectory IDs or separations.

The ZIP metadata inside `config_282.pt` lists `data.pkl`, `byteorder`, `data/0`, `version`, and `.data/serialization_id`. The pickle stream was inspected with `pickletools` only; it was not executed or unpickled. Its tensor metadata reports `ComplexDoubleStorage` with shape `(4,16,16,16,32,3,3)`.

For one limited SU(3) storage sanity check, 128 links were sampled at `x=y=z=0`, `t=0..31`, across all four directions. The observed maxima were:

| Check | Maximum over 128 sampled matrices |
|---|---:|
| `||U†U-I||_F` | `1.2561657694435684e-11` |
| `|det(U)-1|` | `9.906389469592777e-12` |

There are 524,288 links in the declared `4×16×16×16×32` lattice, so this samples only `128/524,288`. It checks neither all links nor plaquette/Wilson-loop conventions, boundary conditions, ensemble equilibrium, topology-sector selection effects, or gauge-action implementation. A separate slow sequential transfer was stopped after approximately 16 MiB; its partial file was deleted. The full tar and full file payloads are not retained in this worktree.

## Text diagnostic

```text
Zenodo metadata: quenched, 16^3x32, Wilson plaquette beta=6, HMC details
  -> tar headers: ten named selected configs + metadata.yml
  -> one .pt ZIP/pickle header: ComplexDoubleStorage, (4,16,16,16,32,3,3)
  -> 128 sampled links: unitarity/determinant residuals about 1e-11
  -> format is plausible for a future parser/kernel development fixture
  -> no full archive hash, BC, ordered chain, matched Nt=16 source, or target C_ij
  -> no F statistical denominator, spectral fit, contamination bound, or force evidence
```

## Next bounded step

If parser/kernel validation is useful, retrieve one specifically named `.pt` file under the public record's stated license, verify the complete file against an authoritative manifest or a captured archive member digest, and document axis/link conventions before interpreting any observable. A single-configuration plaquette/loop smoke diagnostic may test parsing, periodic indexing assumptions and code paths. Treat it as a development fixture only; the Q-sector-selected files cannot establish a representative or ordered chain. F primary still needs a source-compatible `N_t=16` partner, verified boundary/source identity, full target `3×3 C_ij(R,T)` matrices, common spectral and q/h/x bounds, and the frozen statistical/error-budget receipts. Until those inputs exist, leave `NOT_READY/UNCERTIFIED`, `GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`, and sealed inputs closed.
