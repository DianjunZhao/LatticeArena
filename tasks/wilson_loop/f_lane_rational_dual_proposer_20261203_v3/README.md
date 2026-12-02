# F-lane exact-rational finite-dictionary proposer

**Synthetic CPU method evidence only. No production Wilson matrices, sealed inputs, or physical force were read. `physical_score=null`; F remains `GROUND_STATE_FORCE_UNCERTIFIED`.**

The proposer enumerates nonzero PSD matrices formed from primitive rank-one
integer Gram vectors plus the identity, with dyadic relative scales between
`Z_B` and `Z_C`. The vacuous zero/zero pair is omitted. Each candidate is
passed to the existing exact `Fraction` verifier. Only a strict negative
maximum over all rational moment vertices and the entire rational `x` interval
returns `CERTIFIED_EXCLUSION`. The dictionary is incomplete: a search miss
never says the region is feasible.

The diagnostic has three text-described scenarios: (i) a synthetic incompatible
box for which the proposer finds a verified exclusion, (ii) a positive
ground-node point which remains unresolved, and (iii) the same incompatible
box with a one-candidate cap, where the unvisited dictionary is recorded as
`budget_stop` and the region stays unresolved. The diagnostic distinguishes
untested candidates left after a certificate (`early_certificate_stop`) from
candidates outside a configured cap (`budget_stop`). `abstained` counts all
untested candidates; these two stop counts partition that number in the
scenarios. Exact rational values and denominators are in `proposal_cases.csv`
and `summary.json`.

![Rational dual proposal outcomes](proposal_outcomes.png)

Text flow: `synthetic rational outer box -> finite exact PSD dictionary -> exact
reader validates every tried witness -> strict negative excludes; otherwise
retain full region -> distinguish early certificate stop from budget truncation`.

This does not verify a Wilson moment box's joint statistical coverage, `q`
upper bound, omitted-state/thermal/mixed contamination, matched `N_t=16/32`
source, or positive reference-force budget. It is not the larger `3x3`
matrix-moment proposer or an outward x-cell checker.
