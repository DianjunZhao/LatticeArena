# Local Bernstein smear CPU mechanism diagnostic

**Classification:** deterministic synthetic CPU mechanism check only. `physical_score=null`; no physical gauge source, sealed split, GPU, QUDA, or production score was read.

![Operator spectra and gauge-covariance residuals](local_smear_operator.png)

The script generates one periodic `2^3` synthetic SU(3) link field and a second copy under one random local SU(3) gauge transformation. The local feature is the site average of the three normalized real plaquette traces. Four bounded sigmoid control fields are constructed from frozen illustrative coefficients and `D4=I`; no parameter fitting occurs. For `Y=I+H/12`, the dense toy implementation evaluates `P_U=sum_i sqrt(B_i(Y)) D_i(U) sqrt(B_i(Y))` and the two-step Gaussian sandwich `G^2 P_U G^2`, with `G=0.4I+1.2Y`.

Text flow: `synthetic SU(3) links -> local plaquette trace -> four bounded controls + D4=I -> dense Bernstein eigendecomposition -> positivity/contraction spectrum -> random gauge transform -> plaquette/control/P covariance residuals -> compare local P with mean-matched and fixed controls -> anticommutator negative control`.

The positive contraction follows algebraically when `0<=D_i<=I` and the Bernstein blocks are positive and sum to identity. Numerics here check one finite toy instance only. Gauge covariance is checked numerically for one transformed field. The mean-matched and fixed-control operator differences are not losses and say nothing about which smear performs better. The included `D=diag(1,0)`, `B=1/2[[1,1],[1,1]]` anticommutator negative control has a negative eigenvalue, illustrating why the symmetric sandwich order matters.

Not established: learned coefficients, physical held-out improvement, spatially varying monotonicity, matrix-free square-root cost, rigorous rounding/source bounds, same-budget optimizer comparison, or GPU behavior. Keep D11 and Optimize `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. Reproduce from the repository root with `python tasks/optimize_gaussian/local_learned_smear_diagnostic.py`.
