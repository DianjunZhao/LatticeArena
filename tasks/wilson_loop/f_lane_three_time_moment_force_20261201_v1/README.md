# Wilson F-lane three-time spectral-moment force cross-check

**Synthetic deterministic CPU diagnostic only.** No raw Wilson loops, matched `N_t=16/32` data, sealed inputs, GPU, or QUDA were read. The displayed ratio boxes are hand-constructed `±1e-7` arithmetic boxes, not statistical confidence intervals and not finite-`N_t` corrected measurements.

For a positive forward trace `C(T)=sum_n A_n exp(-U_n T)`, define `x_n=exp(-U_n)` and normalize weights at `T=5`. Then `r=C6/C5=E_w[x]`, `v=C7/C5=E_w[x^2]`. If `q_U` bounds the excited-to-ground forward contribution ratio at `T=5`, the ground weight is at least `eta=1/(1+q_U)`. Positivity and the fact that `x_0=max_n x_n` imply `max(r,v/r) <= x_0`; the variance decomposition gives `x_0 <= r + sqrt((1-eta)/eta * (v-r^2))`. Transforming with `U_0=-log(x_0)` yields per-radius energy intervals and then the conservative discrete force interval `U_0(3)-U_0(2)`.

The constructed two-state fixture has ground energies `0.35` and `0.46` at radii 2 and 3, true force `0.110`, and excited-to-ground forward ratio `0.05` at `T=5`. The plot shows that increasing `q_U` widens the conditional interval; the true force remains inside all six intervals. This verifies arithmetic behavior on this fixture only, not statistical coverage.

![Conditional force intervals as q_U widens](force_interval_vs_q_upper.png)

Text flow: `positive C5,C6,C7 at R=2,3 -> simultaneous r/v boxes + same-event q_U -> conditional x0 bounds -> -log energy boxes -> signed R3-R2 force interval -> compare with primary joint-fit result under its own error budget`. Missing any of positive-spectrum evidence, estimator-matched finite-`N_t` correction, joint `r/v` coverage, or `q_U` receipt means `ABSTAIN`; the interval cannot replace the primary joint fit or its calibration.

The helper uses binary64 `nextafter` padding. Python/libm `log` and `sqrt` are not universally guaranteed correctly rounded, so the output is not a formal arbitrary-precision interval proof. It assumes its input box endpoints already enclose the true ratios.

The physical evidence denominator remains `planned/valid/failed/abstained = 1/0/0/1`; F remains `GROUND_STATE_FORCE_UNCERTIFIED`, Wilson C/F remain `NOT_READY/UNCERTIFIED`, and `physical_score=null`.

Next work when authentic source receipts are available: bind raw positive `C5,C6,C7` arrays and IDs; apply the estimator-matched `N_t=16/32` correction; establish simultaneous coverage for both `r/v` boxes at both radii and `q_U` under the frozen F-family alpha ledger; run this reducer as a cross-check beside the unchanged primary nonlinear joint fit; show force interval width, precision-budget remainder, and complete planned/valid/failed/abstained counts. If any shared premise fails, retain `ABSTAIN`.

See `protocol.json`, `summary.json`, and `q_upper_scan.csv` for machine-readable values and hashes.
