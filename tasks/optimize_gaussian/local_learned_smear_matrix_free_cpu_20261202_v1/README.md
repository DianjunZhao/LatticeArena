# Local Bernstein smear matrix-free square-root diagnostic

**Classification:** synthetic deterministic CPU mechanism check only. `physical_score=null`; no physical links, sealed split, GPU, QUDA, production score, or held-out objective was read.

![Observed approximation error and matrix-free work](sqrt_error_and_cost.png)

The scalar degree-d Bernstein approximation is `b_d(x)=sum_k sqrt(k/d) C(d,k) x^k (1-x)^(d-k)=E[sqrt(K/d)]`, with `K~Binomial(d,x)`. Jensen gives `0<=b_d(x)<=sqrt(x)`, and `b_d(0)=0`, `b_d(1)=1`. A tangent-line bound for the concave square root, split at `x=1/(2d)`, gives the conservative uniform error `sqrt(x)-b_d(x)<=1/sqrt(2d)`. Applying this polynomial to `B_i(Y)` preserves positivity and gives `0<=b_d(B_i)<=sqrt(B_i)`. Therefore `b_d(B_i) D_i b_d(B_i)<=B_i` when `0<=D_i<=I`; summing over i preserves `0<=P_d<=I`, and `D4=I` keeps the `Y=I` endpoint exactly in real arithmetic.

The de Casteljau recurrence uses `d(d+1)/2` applications of each `B_i`; each degree-4 block uses four `Y` applications. Ten root actions make the smear cost `20*d*(d+1)` `Y` applications per vector, and the Gaussian sandwich adds four. This is a quadratic-work, stable toy recurrence; the plotted wall times batch dense right-hand sides and are not a production lattice-stencil or GPU benchmark. The general bound on `||P_d-P_exact||₂` is `10/sqrt(2d)` (also at most 1 because both are contractions), so the certified-arithmetic guarantee is conservative at the degrees shown. Observed errors are from one synthetic field only.

Text flow: `synthetic 2³ SU(3) links -> local plaquette controls and fixed D4 -> dense eigensolver exact reference -> matrix-free de Casteljau action for each sqrt(B_i) -> positive sandwiches -> compare P and G²PG² spectra/errors -> plot observed error and Y-call cost`.

Not established: outward floating-point error, source/link provenance, held-out learning, objective improvement, same-budget D06 performance, production memory, or GPU speed. Keep D11/Optimize `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. Reproduce with `python tasks/optimize_gaussian/local_learned_smear_matrix_free_diagnostic.py`.
