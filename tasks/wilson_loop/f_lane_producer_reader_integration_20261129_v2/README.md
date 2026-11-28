# Wilson F producer-to-reader integration

**Classification:** reproducible synthetic CPU interface diagnostic. No production Wilson measurement, GPU/QUDA execution, sealed input, uncertainty calibration, or physical certification is involved.

![Producer-to-reader flow](producer_reader_flow.png)

## Text flow

`96 fixed-seed synthetic raw-matrix blocks -> captured producer manifest / NPZ / lane contract -> full two-sector candidate result -> immutable transfer snapshot with all six producer/consumer source files -> verify producer-embedded raw-file hashes, manifest cross-hashes, split and lane contract -> strict state/kernel axes -> 24 planned q/h/x cells + 8 transition vectors -> compare 72 q/h/x output components -> keep F certification gate abstained`.

The producer fit status is `two_sector_fit_candidate` with Jacobian rank 45/45. Both producer and reader retain 24/24 q/h/x cells; the two-state spectrum supplies 8 transition vectors. Producer-reader comparison matched 24/24 planned cells, covering 72 components with maximum absolute delta 0 at tolerance 1.0e-12.

The reader now captures the producer's original manifest, raw NPZ and lane-contract bytes in the same immutable snapshot as the transfer manifest and candidate result. It checks each raw file against the hash embedded by the producer, then checks the raw manifest's matrix/contract hashes and split against the captured bytes. This establishes byte-level consistency across the handoff; hashes do not authenticate who produced the files or whether the exporter conventions are physically correct. The 72-component producer-reader comparison still calls the shared `_component_values` helper, so its zero delta is not an independent equation derivation.

## Evidence boundary

The 96 blocks are generated from a deterministic toy transfer model with synthetic Hermitian noise. They are not independent gauge configurations and provide no finite-sample coverage, physical overlap bound, matched-`N_t=32` thermal/mixed contamination bound, or static-force uncertainty. The report records `certified=false`, `physical_score=null`, zero authorized production measurements, and certification gate 0/1 valid (1 abstained). F remains `GROUND_STATE_FORCE_UNCERTIFIED`; C finite-`T` Creutz and F ground-state force remain separate `NOT_READY/UNCERTIFIED` lanes.

Input, producer result, reader result, source snapshots and artifact SHA-256 values are retained in this directory. Re-running the report script writes a new directory and will not overwrite this receipt.
