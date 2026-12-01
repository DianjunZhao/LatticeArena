# Wilson F-lane four-time positive-moment force cross-check

**Synthetic CPU diagnostic only.** This adds a necessary spectral moment inequality to the existing T=5,6,7 overlap-bound cross-check. It does not change the F primary estimand (ground-state static force), the C finite-T Creutz estimand, or the production decision contract.

For a common positive forward spectral trace `C(T)=sum_n A_n exp(-U_n T)`, set `X=exp(-U_n)` and use positive T=4 weights. Then `m_j=C(4+j)/C4=E[X^j]`, with `m0=1`. For every fixed vector `z=(a,b)`,

```text
0 <= E[(x0-X)(a+bX)^2] = z^T (x0 M0-M1) z
M0 = [[1,m1],[m1,m2]],   M1 = [[m1,m2],[m2,m3]]
therefore x0 >= z^T M1 z / (z^T M0 z),   x0=exp(-U0).
```

The vector is selected from the centre of each synthetic box, but the numerator and denominator are then outward-evaluated over the **entire** stored binary64 box with `mpmath.iv`. This keeps vector selection from being mistaken for evidence. If the denominator lower bound is not positive or the candidate is not informative, the helper falls back to the existing three-time lower node bound. The existing T=5 `q_U` inequality still supplies the upper node bound; energies and `U0(R=3)-U0(R=2)` follow through `-log`.

![Three-time and four-time conditional force bounds](three_vs_four_time_force_bounds.png)

Across the six `q_U` values, compare old/new force widths in `comparison.csv`. The two-state truth is `0.110`. A weak-overlap three-state case, a rank-one single-state fallback, a wrong-time stencil, and an out-of-order moment control are also recorded. These deterministic fixtures check algebra and interval propagation only; they are not confidence intervals or coverage calibration.

Text flow: `same positive C4..C7 -> m1,m2,m3 box -> centre proposes fixed z -> interval bound on zᵀM1z/zᵀM0z -> max with T5 three-time lower; retain T5 q_U upper -> -log energy boxes -> signed R3-R2 force interval`. Production use additionally requires the same estimator's matched `Nt=16/32` correction, source/configuration IDs, simultaneous four-moment and `q_U` coverage, positive reference-force lower bound, contamination/precision budget, and independent review. Missing any prerequisite means `ABSTAIN`.

The physical evidence denominator remains `1/0/0/1`; F is `GROUND_STATE_FORCE_UNCERTIFIED`, Wilson C/F remain `NOT_READY/UNCERTIFIED`, and `physical_score=null`.
