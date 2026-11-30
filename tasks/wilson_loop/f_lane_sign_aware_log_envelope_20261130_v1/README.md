# Wilson F-lane sign-aware four-corner envelope

**Method-only algebra screen.** No production Wilson data, sealed inputs, GPU or QUDA were read. `physical_score=null`; the absolute stout ground-state force remains uncertified.

## Bound

For ordered corners `W36, W35, W26, W25`, the log-correction stencil uses signs `(-1, 1, 1, -1)`. If `d_j=log(1+q_j+h_j+x_j)` and `0<=d_j<=b_j`, the tight rectangular interval is

```text
[-(b36+b25), b35+b26].
```

For equal `b_j=b`, the interval is `[-2b,2b]`; the legacy triangle envelope is `[-4b,4b]`. With unequal bounds the signed interval can be off-centre, so the reducer reports both interval half-width and zero-centred absolute radius. The implementation compares direct `log1p(q+h+x)` with the factorized upper bound `log1p(q)+log1p(h)+log1p(x)`. The existing production reducer is unchanged.

![Sign stencil and conditional bound comparison](sign_aware_envelope.png)

## Current contract caps as an assumed scenario

At assumed positive force lower bound `f_L=1`, raw component caps `q=1.5%`, `h=1.5%`, `x=1.0%` give legacy component fractions `{'q': 0.059554449975002616, 'h': 0.059554449975002616, 'x': 0.03980132341267233, 'model_truncation': 0.01, 'statistical': 0.05}` and candidate sign-aware component radii `{'q': 0.029777224987501308, 'h': 0.029777224987501308, 'x': 0.019900661706336167}`. After the current model and statistical allowances, the legacy and candidate total relative bounds are `0.218910` and `0.138441`, against the existing `10.0%` limit. Both routes fail the component and total gates under this assumed scenario.

For balanced equal corners, the raw cap satisfying a component budget `epsilon*f_L` changes from `expm1(epsilon*f_L/4)` under the triangle bound to `expm1(epsilon*f_L/2)` under the sign-aware bound. These are planning formulas, not measured q/h/x values. No threshold has changed.

## Denominators and flow

- Algebra scenarios: planned/valid/failed/abstained = `20/20/0/0`.
- Physical evidence gate: planned/valid/failed/abstained = `1/0/0/1`.

```text
four stout corners -> nonnegative log-correction bounds -> apply (-,+,+,-)
  -> signed interval + legacy triangle envelope -> unchanged force gates
  -> force-stencil review + estimator-matched receipts and calibration -> otherwise ABSTAIN
```

Remaining evidence includes an independently reviewed stencil-to-estimator mapping, simultaneous q/h/x corner receipts, a positive force-scale lower bound, omitted-state/model and statistical bounds, and calibration against the primary finite-`N_t` ground-state estimator. The finite-`T` Creutz proxy does not provide those receipts.
