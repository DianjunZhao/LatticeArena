# D06 TV-aware Markov calibration screen

**Synthetic method screen only.** No solver, lattice, production, GPU/QUDA or sealed data were accessed. `physical_score=null`; this does not supply D06 macroblock, training-independence or authorization receipts.

## Exact chain and score design

The macroblock chain is the nonreversible three-state circulant kernel

```text
P = [[0.1, 0.7, 0.2],
     [0.2, 0.1, 0.7],
     [0.7, 0.2, 0.1]],     pi = (1/3, 1/3, 1/3).
```

Its two nontrivial eigenvalues have squared modulus `0.31`; hence `gamma_ps = sup_k (1-0.31^k)/k = 0.69`, attained at `k=1`. The first scored block is drawn from `nu=(pi_0+0.01, pi_1-0.01, pi_2)`, giving the exact input-law TV bound `delta_0=0.01`. Each state represents one nonoverlapping five-configuration macroblock. The three loss scores are deterministic functions of the state and lie in `[0,1]`.

Two frozen panels use the same state paths. In `threshold_boundary`, both comparator risks equal `(10/9) R_W`, so true paired contrasts are zero and any simultaneous lower-bound release is a boundary false release. In `strong_effect`, SLSQP and degree-4 Chebyshev losses are `0.65` and `0.70` in every state while `R_W=0.30`. The reader spends `delta_0` once against its joint event, leaving `alpha_stationary=0.04` and `alpha_per_event=0.04/3` for the positive shared-W denominator and two contrasts.

## Results and denominators

For each panel, the run planned `2000` independent paths of `5000` scored macroblocks; its report counts are:

- `threshold_boundary`: joint coverage `2000/2000` (1.0000), 95% Wilson MC interval `[0.9981, 1.0000]`; conditional releases `0/2000` (0.0000).
- `strong_effect`: joint coverage `2000/2000` (1.0000), 95% Wilson MC interval `[0.9981, 1.0000]`; conditional releases `2000/2000` (1.0000).

Across both panels, path decisions have planned/valid/failed/abstained=`4000/4000/0/0`. Scored blocks per panel are planned/valid/failed/abstained=`10000000/10000000/0/0`. Wilson intervals quantify only the Monte Carlo error of this simulation, not confidence intervals for a physical solver risk.

![Coverage and release-rate diagnostic](coverage_and_release.png)

Text flow: `exact nonreversible macroblock P/pi -> known gamma_ps=0.69 -> initial law with TV=0.01 -> shared 5-configuration block score maps -> current Markov reader (1 TV payment, 3-event alpha split) -> simultaneous lower-bound coverage + boundary false-release / strong-effect release rates`. The Markov theorem is conditional on its exact-chain assumptions; this finite-state screen tests one DGP and does not prove coverage for HMC, optimizer randomness, or the real D06 pipeline.
