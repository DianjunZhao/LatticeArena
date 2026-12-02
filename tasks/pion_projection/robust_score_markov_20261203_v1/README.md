# Pion bounded-risk difference under a known Markov law

**Synthetic CPU method study only.** The estimand is the separate bounded paired block-risk difference, not v1 risk and not the v1 ratio score. `physical_score=null`; no PP/A4P, gauge, propagator, validation or sealed bytes were read.

For each predeclared cell let `X_t∈{−1,+1}`, with stationary mean `theta` and known persistence eigenvalue `rho∈[0,1)`. The paired losses are `L_local=(1+X_t)/2` and `L_candidate=(1−X_t)/2`, so both lie in `[0,1]` and `E[L_local−L_candidate]=theta`. The transition probabilities are `P(−→+)=(1−rho)(1+theta)/2` and `P(+→−)=(1−rho)(1−theta)/2`. The chain starts in stationarity.

The reader computes the finite-state distribution of `K=#{t:X_t=+1}` by dynamic programming. For each observed `K`, it inverts inclusive equal-tail tests to form an interval for `theta`; each of three predeclared cells receives `alpha_risk/3=0.013333…`. For `rho≥0`, the transition kernel is ordered in `theta`, so the two tail equations define the interval. The calculation uses float64 dynamic programming and root finding; this is the exact sampling law for the toy model, numerically evaluated, not an outward-rounded certificate.

The independent holdout rows are generated after the interval rule and alpha allocation are frozen. States inside each 64-block row remain Markov-dependent. The chart compares the model-matched interval with an interval that incorrectly assumes `rho=0`, and shows independent holdout coverage with 95% Wilson intervals.

![Known-Markov bounded-risk interval coverage and workflow](markov_bounded_risk_coverage.png)

At `rho=0.5`, model-matched exact coverage is `0.991` while the iid-assumed interval covers `0.873` under the true Markov law. At `rho=0.9`, the corresponding values are `1.000` and `0.425`. High-persistence matched intervals are wide because 64 adjacent states carry much less information than 64 independent draws. The independent holdout results and cellwise 95% Wilson intervals are in `coverage_by_cell.csv` and `summary.json`.

Text flow: `bounded paired losses -> known stationary two-state Markov law -> finite-state count DP -> equal-tail interval inversion with alpha/3 -> independent holdout panels -> compare with iid misspecification -> no physical score`.

The three risk cells have exact truth by construction and are not physical reference shapes, so the `0.01` reference-coverage budget is reserved and not spent in this method test. Conditional familywise coverage under the matched law is at least `1−0.04=0.96` by Bonferroni, without assuming independence between cells. The displayed exact product coverage assumes the diagnostic cells are independent and is only an additional simulation summary.

The known `rho`, binary loss mapping, fixed finite cell family and known reference set are strong assumptions. A real Pion application still needs raw-source recomputation of amplitude and `q(t;f)`, candidate-blind joint PP/A4P coverage, and an independently justified dependence bound or held-out dependence calibration. This prototype does not calibrate the existing unbounded v1 risk, estimate `rho`, resolve continuous shape boxes, or certify dependence of an actual Markov trajectory. Failures remain in planned denominators, and no v1 code or score was changed.
