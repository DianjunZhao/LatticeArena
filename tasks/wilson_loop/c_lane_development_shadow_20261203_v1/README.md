# C-lane retrospective development shadow

**Status:** `RETROSPECTIVE_DEVELOPMENT_ONLY_NOT_CONFIRMATION`; `physical_score=null`; no release gate changes.

## Data boundary

The reader captured and hash-checked exactly `development.npz`, `development_provenance.json`, and `development.commit.json` for the already-open D-chain development transaction. It validates generation, source fingerprints, configuration IDs 0–99, kernel and loop-array hash. The displayed primary intervals are read from the existing archived summary after checking its manifest digest and matching input hashes; a fresh recomputation is compared within 2e-12. It did not read validation, gap, holdout, confirmation, raw gauge, or GPU files. No raw transaction bytes are copied into this report.

## Compared procedures

At each frozen block length `L=2,5,10`, the original C-lane percentile MBB interval is reproduced. On the same bootstrap indices, six descriptive percentile events are also formed: four corner means in `(W25,W26,W35,W36)` order, the signed projection with fixed `p=(1/4)^4`, and its second moment `U2`. The equal event allocation is `alpha_C/6=0.0041667`; two-sided events use tails `alpha_C/12`, and `U2` uses upper tail `alpha_C/6`.

Those empirical percentiles feed the fixed-midpoint Taylor/log-box intersection. The same box and projection slab are sent to the exact active-face/KKT extrema and two independent interval B&B bounds (natural and slab-aware affine). The affine B&B is a deterministic enclosure of that supplied feasible set, not another confidence procedure.

## Results

- Input: 100 configurations, IDs 0–99, loop-array SHA-256 `513b67dde074d96c89c82395151a0079ca746be63c7dd5ac5c6ea1ae6d243dcc`.
- Frozen primary: point `0.10443172`, hull `0.09531340` to `0.11350806`, half-width `0.00909733`.
- Method endpoints, half-widths, split counts, event bounds, status denominators and KKT-candidate containment are in `summary.json` and `six_event_bounds.csv`.

![Retrospective C-lane method interval comparison](method_intervals.png)

The figure's upper panel places the frozen MBB, Taylor intersection, active-face extrema and both B&B outer intervals on one Creutz-log axis for each `L`. Its lower panel compares descriptive half-widths; the dashed 0.02 line is the existing primary numeric precision target and says nothing about coverage.

## Interpretation and limits

This is strictly a retrospective software/method shadow. D0–99 was already used for development, so no interval here estimates independent confirmation performance. The six percentile summaries do not establish Markov-chain gap, initial-law TV, finite-dependence, same-path U2 coverage, or MBB coverage. The Taylor helper checks algebraic propagation only. The KKT/B&B results bound only the deterministic box/slab constructed from these empirical event summaries. Thus any narrower interval is a sensitivity result, not a more trustworthy uncertainty statement.

Text flow: `exact open D0–99 transaction -> immutable three-file snapshot -> same-index L=2/5/10 MBB -> frozen primary interval + six descriptive event quantiles -> Taylor intersection -> exact KKT and natural/affine B&B cross-check -> retrospective report only; independent calibration/coverage and confirmation remain open`.

The observable remains the absolute finite-`T` Creutz value at `(R,T)=(2,5)`, not the F-lane ground-state static force. Wilson remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.

Rerun with the exact open transaction directory: `python -m tasks.wilson_loop.c_lane_development_shadow --input-root /path/to/s16t16d_development_20261120 --output-dir NEW_DIRECTORY`.
