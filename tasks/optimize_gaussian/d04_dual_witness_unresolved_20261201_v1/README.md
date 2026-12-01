# D04 directional dual-witness screen on v23 unresolved boxes

The v23 Taylor-tangent B&B ended under its frozen two-increment low-yield rule, so this diagnostic tests a different lower-bound construction without increasing the node budget. For any fixed nonzero vector `u` and design `A`,

```text
||P_perp(A) y|| >= |u^T y|/||u|| - ||P_A u|| ||y||/||u||
||P_A u|| <= ||A^T u|| / sigma_min(A)
```

The direction comes from the binary64 center residual, then its stored components are treated as exact dyadic inputs. The eight components of `A^T u`, the norm terms and the rank denominator are enclosed with directed interval arithmetic. If full rank cannot be certified for the box, the new route abstains there. The normal B&B bound remains the default; the witness is opt-in.

![Comparison of the dual witness with existing residual bounds and its effect on v23's full-domain area](dual_witness_unresolved_screen.png)

The screen reevaluated all `56` unresolved feasible leaves in the v23 report. Node-level denominators are in `summary.json`; per-leaf boxes and bounds are in `unresolved_leaf_comparison.csv`. The new witness was usable on `7/56` boxes and abstained on `49` because a full-rank interval premise was unavailable. It was stronger than the existing residual lower bound on `0` boxes, and it newly excluded `0` boxes with total area `0` (`0.000000%` of the full feasible domain). The operational bar for justifying a global replay is `1.0%`, matching the area-gain scale used in the v23 B&B stopping rule. Status: **NO_GO_FOR_GLOBAL_BNB**.

The figure's left panel counts boxes that certify the rank premise, abstain at that gate, improve the existing bound, or become newly excluded. The right panel separates v23's previously excluded area from the newly excluded and still-unresolved area. Text flow: `v23 unresolved leaves -> fixed center residual u -> interval A^T u and sigma_min -> dual residual lower bound -> max with existing bounds -> newly excluded feasible area -> stop or propose a new global replay`.

This is a conditional arithmetic-method screen for one synthetic known-`R`, matrix-normal region. It does not create an Optimize reference, validate the Hotelling model, establish finite-sample coverage, or change D04/D06/D11 status. Global profile classification remains abstained; D04/D06/D11 remain `NOT_READY/UNCERTIFIED`, `physical_score=null`, with sealed inputs closed.
