# Pion anchor-ratio support: analytic boundary check

**Analytic positive-transfer counterexample and curve only. This is not a measured Wilson spectrum. No Pion correlator, gauge field, sealed split, GPU/QUDA, or external support receipt was read. `physical_score=null`.**

For a positive one-state periodic correlator on `T=16`,
`C_f(t)=A[exp(-E t)+exp(-E(16-t))]`. It obeys the exact recurrence
`[C_f(t-1)+C_f(t+1)]/(2 C_f(t))=cosh(E)`, so the fixed `t=4` anchor map
returns `m_eff=E`. This model satisfies positivity and periodicity at every
`E>=0`. At `E=0`, its ratio is 1 and falls below `cosh(0.1)`; at `E=4`, its
ratio is greater than `cosh(3)`. Arbitrarily large `E` gives arbitrarily large
ratio. Therefore positivity and finite temporal extent alone do not prove the
protocol's `[0.1,3]` effective-mass support.

![Anchor ratio support counterexample](anchor_ratio_support.png)

The selected `[0.1,3]` range remains a predeclared analysis domain; it is not
derived from `kappa=0.14`, the `16^3x16` geometry, or the observed sample. Keep
no-clipping behavior. Every planned anchor state must be finite, have positive
`u=C_fold(4)` and `v=[C_fold(3)+C_fold(5)]/2`, and lie inside a deterministic,
source-bound full-plan support receipt. Any invalid or out-of-domain state
causes the anchor route to abstain while retaining the planned denominator.
Do not estimate support from observed extrema. Under the current alpha contract,
the `0.01` anchor budget covers the random mean-box event; support, spectral-bias
and target-alignment bounds must be deterministic. If any of those bounds is
stochastic, version the contract and allocate its error probability before
reading anchor data.

Text flow: `positive periodic single-state model -> exact cosh ratio -> lower
and upper support counterexamples -> classify [0.1,3] as protocol domain only
-> require full-plan deterministic support receipt or ABSTAIN`.
