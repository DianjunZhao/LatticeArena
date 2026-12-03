# D11 root-to-Gaussian operator-error budget

**Synthetic conditional method fixture only.** No production gauge data, propagators, held-out/sealed split, GPU or QUDA input was read. `physical_score=null`; production remains `NOT_READY/UNCERTIFIED`.

## Why a uniform residual receipt is required

The prior odd-Clenshaw fixture propagates 2-norm residuals for a supplied vector. Those values do not establish an operator-norm bound over all inputs. The new reducer therefore accepts only an explicitly scoped `uniform_operator_norm` ledger. A single-vector ledger is a negative control and returns `ABSTAIN`; a hash and scope string still do not prove that a real receipt is true or outward-rounded.

## Propagation

For `U=4Y(I-Y)`, `Z=2U-I` and Hermitian `0<=Y<=I`, the per-stage uniform residual bound is `eZ=16 eY1 + 8 eY2 + 2 eU + eZarith`; each Clenshaw recurrence stage contributes `2 eZ` plus its separately supplied arithmetic terms, and the final combination contributes `eZ` once. The exact shared-root error is then

```text
eS = Bernstein sqrt approximation + binary64 coefficient conversion + uniform Clenshaw residual sum
eK <= 4 eY + 2 eY^2 + (d1+d3)(1+eY) + eK_arithmetic
e(S K S) <= eI(1+eK)(2+eI) + eK + 2 eQ + eodd_arithmetic
eP = sum_{R0,R2,R4}(2 eR + eR^2 + dD(1+eR) + esandwich) + e(SKS) + eP_accumulation
eH <= eG(2 g + eG) + eG2_arithmetic,   g <= 8/5
e(H P H) <= eH(1+eP)(g^2+eH) + g^2 eP(g^2+eH) + g^2 eH + eouter_arithmetic
```

The outer telescoping step also assumes the exact degree-four Bernstein partition establishes `||P||<=1` (controls in `[0,1]`, `D4=I`). This is a receipt precondition; the reducer does not infer it from arbitrary numbers.
The odd-term formula keeps the exact lower Bernstein polynomial `Q` separate from its coefficient/runtime perturbation, avoiding a spurious quadratic factor in the approximation bias.

The fixed-Neumann m=4 adapter now connects its recurrence identity `r_out + U Σ_j E^(m−1−j) r_j` to the same `P` and `G²PG²` reducer. It requires zero incoming-vector error so the composed quantity remains an induced root operator-norm bound; upstream `Y/G` vector errors stay in their own ledger. The bridge uses artificial scalar-identity residuals, so it proves API composition only. For this fixture, the root approximation bound is `13364/84375` and the complete Gaussian sandwich bound is `3985968260005354514732380115907249494186604946631164375763756001686659521500025038516000000141151500000000441/1920000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000`; neither is a measured runtime receipt or a production threshold.

## Text flow and plot

```text
1. source-bound Hermitian Y spectrum [0,1] + degree-d exact Bernstein root polynomial
2. Bernstein scalar approximation + binary64 coefficient conversion + uniform Clenshaw stage residuals -> shared-root operator error eS
3. fixed-Neumann m=4 recurrence residuals -> exact root operator bound -> same shared-root/full-smear reducer
4. fixed-Neumann adapter rejects nonzero incoming-vector error because that is not an induced root-operator residual
5. R0/R2/R4 root-control sandwiches -> direct error sum
6. Y and D1/D3 residuals -> K error; eS and K -> odd S K S error
7. direct sum + odd term + P accumulation -> ||P_hat-P||
8. G residual + G2 arithmetic -> ||G_hat^2-G^2||
9. telescoping outer product -> ||G_hat^2 P_hat G_hat^2-G^2 P G^2||
10. any fixed-vector-only residual, missing uniform scope, source, or proof -> ABSTAIN
11. this diagnostic is synthetic; production status remains NOT_READY/UNCERTIFIED and physical_score=null
```

The left panel separates exact-polynomial root approximation `eQ`, coefficient conversion and synthetic uniform Clenshaw residuals across degree, and marks the fixed-Neumann m=4 root/full-chain fixture at the same 8-action root budget as Bernstein degree 4. The right panel shows the nested terms at degree 128. Under this illustrative ledger the final Bernstein bound falls below one only by degree 128; that is a scale diagnostic, not a pass threshold. The plotted values are exact-rational outputs converted to float for display; they are neither measured hardware errors nor calibrated acceptance criteria.

![Synthetic D11 root-to-Gaussian operator error budget](root_to_gaussian_error_budget.png)

`degree_error_budget.csv` contains the plotted values. `summary.json` preserves exact rational endpoints, receipt hashes, theorem preconditions, denominator and source hashes. The hashes bind only this synthetic payload. `NOT_READY/UNCERTIFIED` and `physical_score=null` remain unchanged.

## Remaining evidence boundary

A production implementation still needs a reviewed canonical `Y` stencil and source/layout identity; independent Hermitian spectrum and Bernstein-partition proofs; per-stage outward **uniform operator-norm** receipts including fused operations, reductions and overflow; direct-root and `K` construction receipts; both `G²` applications; and an independently reviewed whole-chain `epsilon_num` bound. Then run a source-bound CPU reader and authorized GPU smoke. Only after the separate D04 reference and D06 paired-block gates close can this arithmetic budget accompany physical risk and cost comparisons.
