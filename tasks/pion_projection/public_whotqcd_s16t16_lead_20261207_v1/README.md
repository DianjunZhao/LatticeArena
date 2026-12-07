# WHOT-QCD `S16T16` public metadata lead

**Status: `SYNTHETIC_PIPELINE_ONLY` for the existing Pion reader/reducer rehearsal; `PRODUCTION_INPUT_REQUIRED` for Pion evidence.** This report records a new source-locator lead, not a gauge ensemble intake. No configuration payload, valence correlator array, chain receipt, or physical score was obtained.

## What the sources establish

The [WHOT-QCD paper, arXiv:0810.1570](https://arxiv.org/abs/0810.1570), describes an SU(3) standard plaquette gauge action, uses the pseudo-heat-bath algorithm, reports up to a few million configurations across its campaign, and states that the (T=0) subtraction for its β=6.0, (N_s=16) isotropic set uses (N_t=16). The [YITP seminar slides](https://www2.yukawa.kyoto-u.ac.jp/~danwakai.homepage/2008/soryushi/Umeda_081217_e.pdf#page=24) give the more specific metadata row β=6.0, (N_s=16), (N_t=16), (T\simeq0), `350k conf.`. These two documents are one related metadata lead; the count is not doubled and is not a verified file count or sampling denominator.

The geometry and gauge action are close to the frozen Pion target. The sources do not provide raw gauge links, ordered configuration/trajectory IDs, per-file hashes, the chain clock or initial law, the Pion κ=0.14 PP-even and local-A4P-odd correlator arrays, or the same-root E/reference/anchor member join. The slide deck's separate note that some (T=0) configurations are public via ILDG concerns CP-PACS/JLQCD full-QCD material; it does not identify this WHOT-QCD pure-gauge `350k` set as a downloadable package.

The current [JLDG dataset index](https://www.jldg.org/ildg-data/index.html) lists seven full-QCD dataset families and no matching quenched pure-gauge package. This only bounds the JLDG index checked here; it does not establish that no other archive or producer copy exists. The arXiv paper's searchable PDF text has no `http`, `available`, or `archive` locator hit. No author was contacted and no protected or sealed input was read.

## Intake status and denominator

| Stage | Planned | Valid | Failed | Abstained | Meaning |
|---|---:|---:|---:|---:|---|
| Source documents screened | 3 | 3 | 0 | 0 | Paper, seminar slide deck, current JLDG index bytes |
| Candidate ensemble metadata | 1 | 1 | 0 | 0 | One related `S16T16` metadata lead |
| Raw Pion source package intake | 1 | 0 | 0 | 1 | No link bytes, IDs, or chain lineage to bind |
| Production Pion members | 0 | 0 | 0 | 0 | No producer plan was received; the `350k` slide count is not a planned denominator |

Text flow: `paper action/method metadata -> seminar S16T16 / 350k row -> one candidate identified -> no immutable gauge bytes or ordered IDs -> no kappa=0.14 PP/A4P rows or same-root E/reference/anchor -> no chain/coverage/target bridge -> source intake abstains; Pion remains NOT_READY/UNCERTIFIED`.

The next admissible source intake is one immutable, licensed producer/archive root with configuration bytes and IDs, checksums, boundary conditions, update clock and initial-law/coverage receipts. The Pion reader must then derive or join the frozen valence arrays and replay the existing score/anchor pipeline; none of the three production gates is closed by this metadata lead.

## Reproducibility

This was a deterministic, read-only metadata screen, so `seed` is not applicable. Raw public source hashes and retrieval metadata are in `source_hashes.json`; report-file hashes are in `artifact_hashes.json`. Text diagnostics are intentional; no plot is needed for this catalog/source decision.

