# F-lane 3x3 real-symmetric rational dual: expanded finite proposer

**Synthetic CPU/theory evidence only. No production Wilson matrices or sealed inputs were read. `physical_score=null`; F remains `GROUND_STATE_FORCE_UNCERTIFIED`.**

The reader checks exact rational `3x3` moment boxes, exact PSD of real-symmetric
`6x6` dual matrices using every principal minor, and the q constraint over a
whole x interval. It proves the latter by mapping every principal-minor
polynomial of `V^T Z_B V-D` to Bernstein coefficients; nonnegative exact
coefficients are sufficient for PSD on the cell. It then maximizes `Phi` over
the full interval box using exact coefficient signs and both x endpoints.
Only a strict negative upper bound excludes the whole supplied cell.

The expanded proposer has 1276 deterministic candidates. It enumerates all
primitive six-dimensional integer vectors with entries in `{-1,0,1}` and
support at most three. Each direction is tried as a rank-one `Z_C` witness;
each is also tried as `Z_B` with either zero multipliers or one sparse kernel
multiplier from `{1/4,49/100,4/5}`. The compact two-pattern profile remains
available for regression fixtures. This finite search is still not an SDP
solver and is not complete.

Results:

- Cross-channel fixture: `Phi_sup=-3/16`, excluded on `[49/100,51/100]`.
- q-multiplier fixture: `Phi_sup=-3/25`; `x^2-49/100` has nonnegative Bernstein
  coefficients on `[7/10,4/5]`, so the whole cell is excluded.
- Positive spectral control includes `x=1/2`; all 1276 candidates are checked,
  250 are admissible and 1026 fail the sufficient q-PSD checker, and the cell
  remains retained. Its best admissible upper bound is `1/80`.
- A one-candidate cap leaves the second candidate unvisited and retains the
  entire cell. Early-certificate and cap counts are kept separately.

![Exact synthetic matrix dual outcomes and candidate denominators](matrix_dual_outcomes.png)

Text flow: `real-symmetric rational moment box -> bounded 1276-direction PSD Gram proposer
-> exact dual PSD and Bernstein q-cell checks -> exact Phi supremum -> strict
negative excludes; otherwise retain full cell`. Exact values, denominators,
and hashes are in the sibling CSV/JSON files.

This does not cover complex-Hermitian measured intervals, statistical joint
coverage, `q`/thermal/mixed contamination receipts, matched `Nt=16/32` data, or
the positive reference-force/error budget. The Bernstein condition is
sufficient but not necessary, so a failed Bernstein proof is an abstention,
not a claim that the matrix polynomial is non-PSD.
