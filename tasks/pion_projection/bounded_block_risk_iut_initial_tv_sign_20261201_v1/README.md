# Adaptive Pion IUT: signed initial-TV stress

This report reruns the same reversible two-state null under positive and negative scored-path initial-law shifts. It checks that the Markov route uses the absolute TV bound for both the pointwise probability budget and finite-plan mean correction.

![Signed initial-TV stress](initial_tv_sign_stress.png)

For `rho=0.5`, `gamma_ps=1-rho^2=0.75`, `N=20,000`, and `TV=0.005`, stationary alpha is `.04-.005=.035` for the fixed-target family-one test. The exact finite-plan mean shift is `sign * 0.5*TV*(1-rho^N)/(N*(1-rho))`; its sign flips, while the conservative adaptive penalty `2*lambda*TV` and alpha spending stay unchanged. The common-bias shift remains `C=0.002` in raw-score units.

Each sign has `2,500` replicates and a data-dependent target interval that always includes `m*=1.55`. The false-release bars include Wilson 95% intervals; the middle panel compares empirical raw-score mean with the exact finite-plan expectation and stationary `.05` null; the right panel places the exact shift beside the sign-invariant theorem penalty. `signed_tv_results.csv` and `summary.json` retain exact denominators and MC uncertainty.

The report only checks this known chain and score. It does not verify a real `gamma_ps`, a burn-in receipt, target-set coverage, anchor bridge, common-bias receipt, or E-reference. Physical Pion evidence remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, with sealed inputs closed.
