# WHOT-QCD S16T16 public metadata lead

**Acquisition screen: `COMPLETE` for the three listed public documents. Production status: `PRODUCTION_INPUT_REQUIRED`.** This package is a metadata-only source screen. It contains no gauge-link payload, configuration IDs, solver outputs, correlator arrays, or runtime proof. It does not change any planned denominator or production gate.

## Source-supported facts

The [WHOT-QCD paper, arXiv:0810.1570](https://arxiv.org/abs/0810.1570), reports an SU(3) standard-plaquette gauge action, pseudo-heat-bath update, and a beta=6.0, Ns=16 isotropic set whose T=0 subtraction uses Nt=16. The [YITP seminar slides](https://www2.yukawa.kyoto-u.ac.jp/~danwakai.homepage/2008/soryushi/Umeda_081217_e.pdf#page=24) list beta=6.0, Ns=16, Nt=16, T approximately zero, and `350k conf.`. The paper and slide deck are one related metadata lead, not independent ensembles; `350k` is a presentation count, not an authenticated file count, ordered chain denominator, effective sample size, or production planned denominator.

The current [JLDG index](https://www.jldg.org/ildg-data/index.html) lists seven full-QCD dataset families and no matching quenched pure-gauge package. This observation is limited to that index. Neither the paper text nor the slide deck locates raw WHOT-QCD S16T16 files. A distinct statement in the slides that some T=0 configurations are public through ILDG concerns CP-PACS/JLQCD full-QCD data and does not identify this pure-gauge set as an available package.

## Task-specific interpretation

| Task / lane | What this lead can support | Required production input still absent |
|---|---|---|
| Optimize D04/D06 | A source-search lead for an SU(3), beta=6.0, 16^3x16 gauge background. | Candidate-blind immutable E/reference root; frozen kappa=0.14 PP-even/A4P-odd arrays; same-root C/A/f0 enclosures; solver-event authority; paired block IDs and complete failure denominator; numeric-enclosure provenance; dependence/coverage receipts. |
| Optimize D11 | A possible future link-source lead if licensed raw links and IDs become available. | RunSpec-bound links and operator contract; actual binary/compiler/dispatch, layout/address-span and FP-state receipts; all reachable branch and per-node error proof; runtime replay and independent review. Metadata alone cannot exercise D11's kernel. |
| Wilson C lane | A geometry/action-compatible acquisition lead to investigate for independent calibration. | Raw link bytes and ordered chain lineage; frozen stout four-loop rows for the selected finite-T Creutz estimator; independent-chain provenance; joint precision/coverage receipt and review. |
| Wilson F lane | An Nt=16 candidate only. | No matching isotropic beta=6.0, Ns=16, Nt=32 partner was found in this source set. Still required are matched Nt=16/32 3x3 transfer matrices, joint q/h/x bounds, estimator bridge to absolute ground-state force, source-bound contamination bounds, a positive lower bound on F_ref, and independent review. |

## Intake accounting

| Stage | Planned | Valid | Failed | Abstained | Interpretation |
|---|---:|---:|---:|---:|---|
| Public documents screened | 3 | 3 | 0 | 0 | Paper, seminar slides, current JLDG index |
| Related metadata candidates | 1 | 1 | 0 | 0 | Paper and slides identify one candidate, not two ensembles |
| Raw source-package intake | 1 | 0 | 0 | 1 | No locator, payload, IDs, licence, or chain receipt |
| Wilson F matched Nt16/Nt32 pair | 1 | 0 | 0 | 1 | Nt16 metadata only; no matched Nt32 partner in this source set |
| Optimize production units | 0 | 0 | 0 | 0 | No producer plan or D04/D06/D11 planned IDs received |

Text flow: `paper action/method metadata -> slide's exact S16T16/350k row -> one related candidate -> no immutable bytes/IDs/chain lineage -> no Optimize reference/operands/runtime bundle and no Wilson loop rows/matched F matrices -> source intake abstains -> all production gates stay open`.

No archive payload was downloaded, no data holder was contacted, and no sealed, validation, or holdout input was accessed. `physical_score=null` remains in force. The `350k` count is never used as a task denominator.

## Reproducibility

This was a deterministic read-only metadata screen, so a random seed is not applicable. Retrieval byte counts, Last-Modified values, URLs, and SHA-256 digests are in `source_hashes.json`. `artifact_hashes.json` hashes this report, the manifest, and the source-hash record; it excludes itself.
