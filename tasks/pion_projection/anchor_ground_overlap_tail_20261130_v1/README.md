# Pion anchor overlap and small-eigenvalue tail bridge diagnostic

**Synthetic analytic boundary check only. No correlator bytes, receipts, sealed split, propagator, GPU, or QUDA data were read.**

## Positive-spectrum ground-overlap bridge

The exact fixture uses a positive periodic two-state PP spectrum with masses `(0.15,0.90)` and `t=4` spectral weights `(0.70,0.30)`. From `C2...C6`, it forms `r=(C3+C5)/(2C4)`, `v=(C2+2C4+C6)/(4C4)`, then propagates the conditional bound `cosh(E0) >= r - sqrt((1-eta)/eta * (v-r^2))` under a supplied `w0>=eta` premise.

|eta floor|identified mass interval|width/R|contains true m0|interpretation|
|---:|---:|---:|:---:|---|
|0.200|[0.000000000,0.519156214]|0.179019|True|CONDITIONAL_TOY_PREMISE_HOLDS|
|0.350|[0.000000000,0.519156214]|0.179019|True|CONDITIONAL_TOY_PREMISE_HOLDS|
|0.500|[0.000000000,0.519156214]|0.179019|True|CONDITIONAL_TOY_PREMISE_HOLDS|
|0.600|[0.000000000,0.519156214]|0.179019|True|CONDITIONAL_TOY_PREMISE_HOLDS|
|0.700|[0.150000000,0.519156214]|0.127295|True|CONDITIONAL_TOY_PREMISE_HOLDS|
|0.750|[0.228473747,0.519156214]|0.100235|False|ABSTAIN_FALSE_ETA_PREMISE|

At the exact toy floor `eta=0.70`, the identified interval contains and nearly recovers `E0=0.15`; weaker floors leave the lower endpoint at zero for this mass mixture. The `eta=0.75` row is deliberately false for this toy. Its apparently tighter interval excludes the known ground mass, which demonstrates that the reader cannot certify the overlap receipt from correlator moments; `eta` must come from independent evidence.

## Small-eigenvalue tail moment and clipping

For the declared envelope `|Y|<=A sigma_min^(-k)`, `P(sigma_min<=s)<=K s^nu`, the script uses `A=1`, `k=1`, `p=2`, `s0=1`, `K=0.01`, so `q=kp=2`, and computes `M_p=A^p[s0^(-q)+K nu/(nu-q)s0^(nu-q)]` only when `nu>q`. It then applies the exact clipping bias constant `(p-1)^(p-1)/p^p=1/4`. The plotted `tau` gives the minimum threshold if clipping alone consumes the full illustrative `C/R<=0.01` budget at `R=2.9`; any other bias bridge requires additional budget. At `nu=2` the diagnostic abstains because this envelope gives no finite second moment.

|nu|nu-kp|moment upper|clip bias upper at tau=10|tau for clipping-only C/R<=0.01|status|
|---:|---:|---:|---:|---:|---|
|2.000|0.000|ABSTAIN|ABSTAIN|ABSTAIN|ABSTAIN_NO_FINITE_MOMENT_FROM_TAIL_ENVELOPE|
|2.010|0.010|3.01|0.07525|25.9482759|CONDITIONAL_FINITE_TAIL_MOMENT|
|2.025|0.025|1.81|0.04525|15.6034483|CONDITIONAL_FINITE_TAIL_MOMENT|
|2.050|0.050|1.41|0.03525|12.1551724|CONDITIONAL_FINITE_TAIL_MOMENT|
|2.100|0.100|1.21|0.03025|10.4310345|CONDITIONAL_FINITE_TAIL_MOMENT|
|2.250|0.250|1.09|0.02725|9.39655172|CONDITIONAL_FINITE_TAIL_MOMENT|
|2.500|0.500|1.05|0.02625|9.05172414|CONDITIONAL_FINITE_TAIL_MOMENT|
|3.000|1.000|1.03|0.02575|8.87931034|CONDITIONAL_FINITE_TAIL_MOMENT|
|4.000|2.000|1.02|0.0255|8.79310345|CONDITIONAL_FINITE_TAIL_MOMENT|
|6.000|4.000|1.015|0.025375|8.75|CONDITIONAL_FINITE_TAIL_MOMENT|

![Overlap and tail sensitivity](overlap_tail_sensitivity.png)

## Text flow and denominators

`same positive PP snapshot C2...C6 -> simultaneous r/v box -> independent eta receipt -> conditional ground-mass set -> independent E-chain target bridge -> common-bias ledger -> otherwise ABSTAIN`

`independent sigma_min tail receipt -> require nu>kp -> finite M_p -> fixed tau -> clipping-bias upper -> allocate within C/R -> add map/target bridge terms`

Formula cells P/V/F/A=`16/14/0/2`; physical-evidence denominator=`1/0/0/1`. The formulas and chart do not estimate `eta`, `A`, `k`, `p`, `K`, `nu`, `s0`, chain gap/TV, or the PP-even/A4P-odd bridge. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.
