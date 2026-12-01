# D11 full-slice public-byte `G² P₄(H) G²` CPU arithmetic diagnostic

**Evidence class: public-data CPU arithmetic development.** The allow-listed reader authenticated the pinned Q0 archive bytes (`de765fdf1cd7cfe310f5ac1c82a18da98606ce0f4170b1b142378e2ceb0c1bc9`), then the diagnostic used all 3 spatial directions and all `12288` links in the selected `t=10` slice of shape `16³`. It converts `(mu,x,y,z,t,c,c)` to the consumer's `(direction,z,y,x,c,c)` layout without cropping, rewrapping or interpolation.

![Full-slice exact-dyadic sandwich error budget](fullslice_sandwich_error.png)

The exact-dyadic stored-link residual satisfies `epsilon <= 3.113436260207e-08`, with `planned/valid/failed/abstained = 12288/12288/0/0`; the supplied `1.0e-07` CPU acceptance cap exceeds it. The full `X` matrix-free operator has dimension `12288`, `221184` nonzero entries and `221184` exact Hermiticity comparisons. Its row-sum norm upper endpoint is `1.71183444235`.

For a deterministic RHS (seed `20261203`), controls `[0.2, 0.4, 0.6, 0.8, 1.0]`, `alpha=0.1` and two `G` steps on each side, the instrumented pre/filter/post CPU output equals `apply_gaussian_sandwich_cpu` bytewise. Exact Fraction arithmetic verifies

```text
computed − G² P₄(X) G² ψ = G² P₄(X) d_pre + G² d_filter + d_post
```

The exact output-error norm upper is `4.720540e-14`; the propagated pre/filter/post upper bound is `2.367352e-13`. `error_budget.csv` and `summary.json` preserve the exact rational endpoints and each stage's full denominator. The graph's decimal labels are for readability only.

Text flow: `pinned Q0 bytes -> full spatial slice link receipt -> exact sparse periodic X -> CPU pre-G² / degree-4 Clenshaw / post-G² -> exact stage-error identity and norm bound -> stop before production inference`.

## Scope

This extends the prior full-slice Clenshaw arithmetic screen to the outer Gaussian stages for one complete spatial slice. It remains a CPU arithmetic exercise on a topology-selected quenched gauge-only development fixture: it does not certify determinant-one SU(3), production source authorization or hardware kernels; it does not sample the task's bounded block-risk estimand, train W, run SLSQP, or compare costs and scores. Q0 is not an Optimize RunSpec source and does not close D04/D06/D11 production gates. Keep `NOT_READY/UNCERTIFIED`, `physical_score=null` and sealed data closed.

Reproduce with `python -m tasks.optimize_gaussian.d11_public_fullslice_sandwich_diagnostic`. Output creation is no-clobber.
