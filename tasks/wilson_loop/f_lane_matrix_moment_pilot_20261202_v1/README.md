# Wilson F-lane matrix-moment pilot

This is a deterministic synthetic CPU diagnostic for necessary matrix
Hausdorff-pencil conditions. It does not read Wilson-loop data.

## Result

- Synthetic scenario denominator: planned/valid/failed/abstained =
  3/3/0/0 (two positive common-spectrum fixtures and one correctly rejected
  matrix negative control).
- Physical-evidence denominator: 1/0/0/1; the production F gate remains
  GROUND_STATE_FORCE_UNCERTIFIED, with physical_score=null.
- Positive synthetic nodes: x(R=2)=0.78,
  x(R=3)=0.71. Their toy contrast is
  log(x2/x3)=0.09402895. It has no uncertainty interval and is not a force
  estimate.
- In the negative control, every M_j is positive definite and both diagonal
  scalar sequences pass at x=1/2; the full ground-subtracted B has minimum
  eigenvalue -0.10000000.
  A PSD ground subtraction cannot repair that direction because its block
  contribution to B is PSD.
- Common unitary congruence changes the checked pencil spectra by at most
  6.661e-16 in this float64 fixture.
- Independent exact rational real-symmetric cross-check: the positive fixture
  passes, while the matrix negative control is rejected with exact B principal
  minor -1/100
  on indices [0, 3].

## Text flow

fixed synthetic positive matrix spectra -> subtract x^j G -> check N0, A,
B, xA-B -> diagonal scalar counterexample passes but full B fails -> common
unitary basis change preserves eigenvalues -> record toy log(x2/x3) only ->
no real Nt=16/32 matrices or coverage receipts -> F remains
GROUND_STATE_FORCE_UNCERTIFIED.

## Scope and limits

The conditions A >= 0, B >= 0, and x A - B >= 0 are necessary for the
residual positive matrix measure on [0,x]; passing them is not sufficient
for full moment feasibility. Computation uses a dense float64/complex128
eigensolver with absolute tolerance 1e-10 and no outward eigenvalue
enclosure. The exact rational companion checks all principal minors for
real-symmetric fixed inputs; it does not enclose complex measurement intervals
or search candidate nodes/weights. The fixtures do not provide a joint matrix interval, cross-chain
covariance, simultaneous coverage, kernel-indexed q, matched-Nt=32
thermal/mixed contamination, omitted-state envelope, or the absolute-force
error budget. No source or sealed data were opened.

Reproduce with the command:

    python -m tasks.wilson_loop.f_lane_matrix_moment_pilot_diagnostic

moments.csv contains every complex matrix entry as real and imaginary
columns; cases.csv, summary.json, and protocol.json record the checks,
denominators, and source hashes. artifact_hashes.json covers the generated
report files except itself.
