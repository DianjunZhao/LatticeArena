# Pion target-specific support feasibility diagnostic

This is a deterministic analytic screen, not a simulation or physical measurement. For the clipped squared-error contrast,

```text
s(m) = ((m-r)^2 - (m-c)^2) / R^2,  t=(m-L)/(U-L)
M(t) = max(t^2, (1-t)^2)
```

When `r,c,m` lie in the frozen prediction domain and its width is at most `R`, a valid block has `|s(m)| <= M(t)`. A failed planned block remains `-1`. Mapping the wider support `[-1,M(t)]` to `[-1,1]` scales the existing support-gap Markov radius and the finite-plan mean-TV penalty by `lambda(t)=(1+M(t))/2`; the separately budgeted anchor/common-bias shift stays in original score units. The report compares the resulting optimistic LCB ceiling with the current support-only route.

At `m=1.55` (`t=0.5`), `M=0.25` and `lambda=0.625`. With the declared planning values `N=4000`, `gamma_ps>=0.20`, `alpha_score=.04`, and `TV=.001`, the existing Eq. (3.26) radius is `0.3200230947`. Even if every valid score attained its maximum and there were no failures or anchor shift, the current bound's best-case LCB ceiling is `-0.0720231`; the target-adaptive candidate raises it to `0.0487356`, still below the strict `.05` gate. The same idealized candidate first exceeds the gate at `N=4036` (`0.0500252`); this is only a necessary feasibility threshold, not an adequate production plan or power guarantee.

The left panel shows these ceilings across target position; the right panel shows the strict-threshold screen at the midpoint. If a reported target set contains `t=.5`, the `N=4000` target-adaptive route cannot jointly pass under the declared bounds regardless of observed predictions. A ceiling above `.05` only means a pass is not ruled out by this particular support bound. No `gamma_ps`, TV, anchor coverage, common-bias, E-reference, source identity, or physical score is certified here; Pion stays `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.

The existing IUT reducer is unchanged. Any implementation of the target-adaptive route still needs an independently reviewed per-target score schedule and hash binding, a concavity/endpoint proof in the random-target-set argument, failure-denominator tests, and independent coverage receipts before entering the evidence adapter.
