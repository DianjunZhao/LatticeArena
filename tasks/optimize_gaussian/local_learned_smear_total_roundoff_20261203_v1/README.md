# D11 full factorized `G²PG²` conditional roundoff envelope

**Conditional CPU arithmetic model only.** No production gauge, propagator, holdout/sealed input, GPU, or QUDA data was read. `runtime_uniform_receipt=false`, status remains `NOT_READY/UNCERTIFIED`, and `physical_score=null`.

![Full D11 conditional roundoff envelope](total_roundoff_envelope.png)

## Bound and operation DAG

Each vector stage carries an exact-map norm cap `N` and a uniform affine error `E=alpha*||x||₂+beta`. For a rounded complex-vector add, the added local term is `u*(M1+M2)+h`, where `Mj=(Nj+alpha_j)*||x||₂+beta_j` and `h=2^-1075*sqrt(2*3V*n_rhs)` is rounded outward. A real scalar multiply uses the exact coefficient conversion error plus `u*abs(stored)`; each captured diagonal `D_i` uses its infinity norm. Powers of two in `2*Z` and `4*(Y-Y²)` are exact while finite. All coefficients and error propagation are accumulated with exact `Fraction` arithmetic.

The modeled source order is `G -> G -> P -> G -> G`, with P accumulated as `R0 D0 R0`, `R2 D2 R2`, `R4 D4 R4`, then `Q4 K Q4`. Each root computes `Zx=2*[4*(Y(x)-Y(Y(x)))]-x` and runs the degree-4 Clenshaw recurrence. Two root applications, four K callbacks, twelve even-branch callbacks and four outer G callbacks give 36 separate Y actions. `R2` applies the stored `sqrt(6)` multiplier on each side; the conversion error is bounded from `|s_hat²-6|/(s_hat+12/5)`.

For the fixed `4³ x 3` identity-link fixture with one RHS, the total conditional all-input envelope is `alpha≈4.569408e-12` and `beta≈7.658018e-319`; hence unit-norm input error is at most `≈4.569408e-12`. The domain cap is `||x||₂ <= 10^305.97`; it was derived by requiring every modeled array stage to remain below `DBL_MAX/2` and each Y callback input below `DBL_MAX/16`. Exact rational values remain in `summary.json`.

The exact degree-4 root polynomial is contractive on the frozen spectrum. `K` has norm at most `25/32`, using `0<=D_i<=I` and `spec(Y) subset [1/8,7/8]`; the exact positive Bernstein partition with `D4=I` gives `||P||<=1`. The Gaussian cap is `||G||<=29/20`.

A single seeded CPU RHS was compared with an exact Fraction `G²PG²` target: observed residual upper `≈1.741084e-16`, conditional envelope `≈4.569408e-12`, ratio `≈3.810305e-05`. This only attempts to falsify the operation model; it is not proof of the all-input theorem.

## Evidence boundary

The `Y` callback bound assumes at most 11 correctly rounded real operations per 3-term complex dot component and at most two `u` plus two half-min-subnormal terms for complex-array `/12`. A one-component NumPy control exceeded a one-`u` division assumption, which is why the model uses `2u`. The active NumPy/BLAS configuration still does not attest the actual matmul reduction tree, FMA policy, threading, deployed source, or GPU implementation. Captured float64 `D_i` values are treated as the target; feature/plaquette/sigmoid generation is excluded.

This is a bounded-domain affine output-error bound for a nonlinear rounded computation, not an induced linear operator norm. It has not been propagated through the actual measured correlator/normalization to `C`, `A`, `f0`, `q=C/(A f0)`, and clipped block-risk. The existing D06 numeric reader requires positive denominator boxes before it emits q intervals. A producer-owned runtime receipt and score-map sensitivity are still required before this bound can enter D06 risk or compare against `r_star=10/9`.

Text flow: `Y callback contract + exact rational source -> actual Y(Yx) Clenshaw DAG -> coefficient/diagonal/axpy arithmetic -> R0/R2/R4 and K -> ordered P sum -> G² outer chain -> finite input cap -> exact target falsification -> missing runtime receipt or score-map sensitivity => ABSTAIN`.
