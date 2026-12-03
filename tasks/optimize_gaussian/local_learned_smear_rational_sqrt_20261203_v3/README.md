# Positive rational and fixed-polynomial lower approximations to `sqrt(U)`

**Exact scalar theory fixture only.** No production or sealed data, GPU or QUDA input was read. Optimize remains `NOT_READY/UNCERTIFIED`; `physical_score=null`.

## Candidate and proof

For `x=t^2` with `t in [0,1]`, define `q(x)=2x/(1+x)`. Then

```text
sqrt(x)-q(x) = t(1-t)^2/(1+t^2)
0 <= q(x) <= sqrt(x) <= 1
q(0)=0, q(1)=1
sup_[0,1] (sqrt(x)-q(x)) <= max t(1-t)^2 = 4/27
```

For Hermitian `U` with spectrum in `[0,1]`, functional calculus gives `Q(U)=2U(I+U)^(-1)=2[I-(I+U)^(-1)]`, a positive contraction below `sqrt(U)`. The odd factorization then has ideal exact-arithmetic error at most `2*(4/27)=8/27` for any positive-contraction `K`. Multiplication by the existing Gaussian norm cap gives the conditional outer bound `(8/5)^4*(8/27) = 1.94180741`. This does not include any finite-precision or inverse-solve error.

`A=I+U` is Hermitian positive definite with spectrum `[1,2]` and condition number at most `2`. The exact rational action still needs an outward inverse-action error bound uniform over all unit right-hand sides. Ordinary adaptive CG is generally right-hand-side dependent; a residual from one solve is insufficient for operator-level propagation.

There is also a fixed linear polynomial version. Let `E=(I-U)/2`, so `0<=E<=I/2`, and set `Q_m(U)=U sum_(j=0)^(m-1) E^j = Q(U)(I-E^m)`. Then `0<=Q_m<=Q<=sqrt(U)<=I`, `Q_m(0)=0`, `Q_m(1)=I`, and `||Q-Q_m||` is bounded by `2^(1-m) m^m/(m+1)^(m+1)`: use `q(x)<=2x` and maximize `x(1-x)^m` at `x=1/(m+1)`. Therefore `||sqrt(U)-Q_m||<=4/27+2^(1-m) m^m/(m+1)^(m+1)`. This is sharper than the simpler `4/27+2^-m` bound. The full odd-root pair uses `4m` `Y` actions, so the factorized-smear total under the existing count is `16+4m`, equal to degree-`m` Bernstein at the same accounting convention. This all-RHS bound is analytic for the exact polynomial, not a binary64/GPU receipt.

The callable synthetic-`Y` shadow builds the full small matrix for `Q_m` by applying the matrix-vector interface to a basis, then checks its spectral-norm discrepancy against `sqrt(U)`. It also checks positive contraction and counts calls. This fixture confirms consistency on the selected spectrum; it does not establish production-source identity, floating-point outward error, or a cost advantage on lattice data.

## Comparison and status

The figure compares the exact rational scalar bound, the sharpened fixed-polynomial uniform bound, and the existing Bernstein bounds at equal structural `Y`-action count. Exact numeric rows are in `summary.json`; by degree 32 the Bernstein bound `0.125` is tighter than the fixed-polynomial floor approaching `4/27`. Thus the fixed polynomial is a promising small-degree bound candidate, not a measured or production winner. Total walltime, source-bound floating error, and paired D06 risk remain unmeasured.

![Rational square-root error and structural cost](rational_sqrt_error_and_cost.png)

The exact rational scalar grid has 101 valid points; two malformed controls abstain (planned `103`, valid `101`, failed `0`, abstained `2`). The fixed-polynomial grid has `606/606/0/0` valid exact-rational points. The callable operator shadow has `6/6/0/0` finite matrix cases and checks all-right-hand-side operator norms for its fixed 9-dimensional fixture. Production receipt denominator remains `1/0/0/1`. `summary.json` contains the exact proof statement, all grid values, source hashes and complete text flow; `artifact_hashes.json` binds the report files.

```text
Y spectrum/source review -> U in [0,1] -> exact rational Q(U) and scalar bound
  -> fixed Neumann polynomial Q_m with all-RHS spectral bound and endpoint preservation
  -> synthetic full-operator norm shadow -> add finite-precision outward receipt
  -> compose into S K S and G² P G² -> compare matched Y-action and measured total cost
  -> if any source/spectrum/uniform-residual/cost receipt is absent: NOT_READY/ABSTAIN
```

This does not replace the fixed degree-4 Bernstein/Chebyshev strong baseline, does not alter either D06 contrast, and does not provide a physical score. Next compare the fixed-polynomial and Bernstein/Clenshaw implementations on the canonical matrix-free `Y` workload with identical `Y`-action, setup, and walltime accounting; add an outward binary64 receipt before passing either result to the full-operator reducer.
