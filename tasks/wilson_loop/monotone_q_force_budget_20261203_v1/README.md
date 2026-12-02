# Wilson F-lane monotone-q force envelope

**Conditional CPU method diagnostic.** It reads no Wilson measurements, sealed inputs, GPU data or QUDA output. `physical_score=null`; F remains `GROUND_STATE_FORCE_UNCERTIFIED`.

## Derivation

For a positive forward spectrum, the contract defines

```text
q_R(T) = sum_n |Z_n(R)/Z_0(R)|^2 exp(-gap_n(R) T),  gap_n > 0.
```

Therefore `q_R(6) <= q_R(5)`. With `S=h+x >= 0`, write
`delta_R(T)=log(1+q_R(T)+S_R(T)) = log(1+q_R(T)) + eta_R(T)`, where
`eta=log(1+S/(1+q))` lies between zero and `log(1+S)`. The q part of the
T=5 effective-energy contamination is in `[0, log1p(q_R(5))]`; the R=3 minus
R=2 force contribution is in
`[-log1p(q_R2(5)), +log1p(q_R3(5))]`. It needs only the two T=5 q upper bounds.
For h+x no time-monotonicity is assumed. Its force interval is bounded by the
crossed endpoints
`[-log1p(S_R3(6))-log1p(S_R2(5)), +log1p(S_R3(5))+log1p(S_R2(6))]`.
The h+x component envelope is applied to both separate h and x gates; it is
counted once in the total systematic sum.

![Monotone q interval and force budget comparison](monotone_q_force_envelope.png)

The left panel compares the uniform raw q cap from the existing four-corner
triangle bound and the conditional monotonic route across 50 illustrative
positive force lower bounds. At a fixed force scale, the algebraic q cap is
four times larger; for a uniform joint h+x cap, the crossed-endpoint route
allows twice the old four-corner cap. The middle panel shows one synthetic
corner set and the separate component envelopes. The right panel lays out the
assumption path and keeps the thermal/mixed term nonmonotone.

The deterministic formula cases are `2/2/0/1` (planned/valid/failed/abstained),
with the nonmonotone control `q(5)=0.02, q(6)=0.05` excluded by the theorem
precondition; its negative `delta_q=-0.02898754` falls outside the
required nonnegative q-bias interval.
The independent positive-spectrum stress draws are `4096/4096/0/0`;
they check enclosure for one fixed generator and are not coverage or physics
tests. The physical evidence denominator remains `1/0/0/1`.

## Limitations and next gate

This shortcut applies to the forward-q contribution at the T=5 effective
energy. It does not establish that the fitted `U0` from the selected multi-state
GLS equals that estimator; a separate fit-model truncation bound must cover that
transfer. If the transfer-matrix representation, endpoint convention, positive
gaps, or simultaneous q/h+x coverage is not established, keep the existing
four-corner bound or abstain. The diagnostic does not estimate q, h+x, the
positive force scale, statistical coverage or model error. A future reader
integration must compare both routes on the same immutable snapshot, preserve
the original conservative result, bind the spectral-review receipt, and test
that every missing assumption returns `ABSTAIN`.
