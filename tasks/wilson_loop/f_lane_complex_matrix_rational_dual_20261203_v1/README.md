# F-lane exact complex-Hermitian dual: synthetic CPU diagnostic

**Synthetic method evidence only. No production Wilson matrices, sealed inputs,
or coverage receipts were read. `physical_score=null`; F remains
`GROUND_STATE_FORCE_UNCERTIFIED`.**

Each complex matrix entry is an object with exact rational `re` and `im`
components. Interval endpoints are allowed componentwise. The reader enforces a
zero diagonal imaginary part and exact conjugacy between upper and lower
triangles. It maps `H=A+iB` to `R(H)=[[A,-B],[B,A]]`. A two-block dual is
permuted to the checker layout `[Re block0, Im block0, Re block1, Im block1]`;
without this permutation, the polynomial q block would mix the real/imaginary
sector with the moment block index.

The trace identity is
`Tr(R(Z) R(M)) = 2 Re Tr(Z^dagger M)`. The returned `max_phi_upper_exact` is
the complex pairing, while `max_phi_upper_exact_realified` carries the value
before dividing by two. Each kernel-indexed q/lambda diagonal is duplicated in
the real and imaginary slots. That is one physical constraint per kernel, not
six independent kernel bounds.

The finite exact proposer has three unique witnesses: two compact real
witnesses and a phase-rotated cross-channel witness with an imaginary entry.
Results include a pure-imaginary cross-channel exclusion, an interval with
`Im M2[0,1] in [1/20,1/10]`, the q-multiplier exclusion, a zero-margin retained
cell, a positive spectral node retained, and candidate cap/early-stop controls.
The figure plots complex-pairing margins against zero and separately shows
checked versus unvisited candidates.

![Complex-Hermitian synthetic dual margins and candidate counts](complex_dual_outcomes.png)

Text flow: `Hermitian Re/Im interval box -> block-aware exact realification ->
duplicated q diagonals -> exact PSD/Bernstein checks -> divide pairing by two ->
strict negative excludes; otherwise retain or abstain`. Exact values, scenario
denominators, source hashes and artifact hashes are listed in the sibling
JSON/CSV files.

The three-candidate complex dictionary is deliberately small and incomplete;
it does not rotate the 1276-point real dictionary over a full complex family.
Entrywise boxes can lose correlations and widen bounds. No de Casteljau
subdivision is implemented, so a failed Bernstein sufficient proof retains the
full cell. No production q/thermal/mixed contamination receipt, matched
`Nt=16/32` matrices, joint coverage, positive reference-force bound or force
error budget is present. The existing real proposer remains the broader finite
search path.
