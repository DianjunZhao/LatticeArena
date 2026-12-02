# Wilson C-lane fixed midpoint pilot diagnostic

**Classification:** synthetic interval-input comparison only. No Wilson loop bytes, gauge configurations, sealed inputs, GPU or QUDA were read. `physical_score=null`.

## Decision and formula

For each normalized SU(3) loop corner, the exact support is `[-1/2,1]`. The predeclared midpoint is therefore `p_i=1/4` for all four corners. With `s=(-1,+1,+1,-1)` and `g_i=s_i/p_i`, `g dot p=0`; no pilot configurations or pilot loop measurements are needed. The existing six-event ledger remains: four loop means, the signed projection mean, and its second-moment upper event.

![Two conditional intervals and their widths under the shared synthetic summary inputs](pilot_interval_width.png)

The second row uses the previously used synthetic reference pilot `(0.24,0.19,0.21,0.17)` only to compare widths. Both rows reuse the same synthetic loop-mean boxes, synthetic projected-mean half-width `0.0015`, and illustrative `U2=0.018`; those are not calibrated event receipts. If the fixed midpoint gives a wider interval, the user pays a precision cost for avoiding a separately sampled pilot. The figure is not an empirical method ranking.

## Text flow and boundary

```text
protocol fixes p=(1/4)^4 from support before data access -> same-path loop means + signed projection + U2 events
 -> Taylor remainder and log-box intersection -> compare interval width with any prior pilot convention
 -> source/coverage/dependence receipt missing => conditional diagnostic only, NOT_READY/UNCERTIFIED
```

This removes the need for an independent pilot sample from the Taylor cross-check. It does not remove the six-event Markov coverage obligations, the paired MBB coverage calibration, the finite-T Creutz primary, or the `0.02` precision gate. Production C remains `NOT_READY/UNCERTIFIED`, physical evidence denominator `1/0/0/1`, and `physical_score=null`.

Reproduce with `python tasks/wilson_loop/c_lane_fixed_midpoint_pilot_diagnostic.py`.
