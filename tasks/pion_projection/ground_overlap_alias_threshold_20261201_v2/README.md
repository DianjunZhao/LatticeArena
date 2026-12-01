# Pion ground-overlap floor versus a positive-spectrum alias

**Exact synthetic moment diagnostic plus a frozen analytic score-gate calculation.** No Pion correlators, anchor chain, E-reference, sealed inputs, GPU, or QUDA data were read. `physical_score=null`.

## Exact overlap threshold

The saved positive spectra have exactly equal rational moments `m0..m3`. The base ground node/weight is `3/2, 1/4`; the alternative is `5/4, 1/32`. Because the overlap condition is inclusive (`w0 >= eta`), the alternative still satisfies `eta=1/32`. It is excluded only for `eta>1/32`; the base witness remains eligible through `eta=1/4`. Above `1/4` this pair no longer contains either witness. This threshold answers only when this particular alias pair is removed.

|eta floor|base allowed|alternative allowed|pair remains|
|---:|:---:|:---:|:---:|
|0/1|True|True|True|
|1/64|True|True|True|
|1/32|True|True|True|
|17/512|True|False|False|
|1/16|True|False|False|
|1/8|True|False|False|
|1/4|True|False|False|
|5/16|False|False|False|

The ground energies from these exact witness spectra are `0.962423650119` and `0.693147180560` `a_t m_pi`; their gap is `0.269276469559`. The selected common-bias design has `C/R=0.010`, `R=2.9`, so the two-sided width allowance is `2C=0.058`. The alias gap is `4.643×` that width allowance. If `eta<=1/32`, this witness pair alone prevents the moment-only set from meeting that width. If `eta>1/32`, this pair is removed, but other spectra may still widen the feasible set; no global `C` bound follows.

![Overlap floor, C budget, and N=4000 midpoint release screen](overlap_alias_and_midpoint_gate.png)

## The score-chain gate is separate

- `N=4000`: best-case adaptive LCB ceiling `0.04873557` against strict threshold `0.05`; can pass under this ceiling: `False`.
- `N=4036`: best-case adaptive LCB ceiling `0.05002524` against strict threshold `0.05`; can pass under this ceiling: `True`.

Under the frozen planning assumptions, the first block count whose idealized ceiling exceeds 0.05 is `4036`. The `N=4000` midpoint is already ruled out in the most favorable score-mean case; removing the spectral alias does not repair that score-chain limit. `N=4036` only clears by a tiny theoretical margin and omits failures, anchor shift, and power uncertainty.

## Text flow and denominators

`exact shared moments -> compare eta with exact witness weights -> eta>1/32 removes this alternative only -> compare remaining full feasible set against 2C -> separately check best-case N=4000 midpoint LCB -> production still abstains without independent eta/C/reference/gap/TV receipts`

Exact eta scenarios P/V/F/A=`8/8/0/0`; midpoint support-bound calls P/V/F/A=`2/2/0/0`; physical anchor+score evidence=`1/0/0/1`. These are formula/witness counts, not measured samples or coverage. The floor, `C/R`, Markov gap/TV, and spectral moments all remain unverified for the physical ensemble.

## What remains open

A production `eta` must be a lower confidence bound on the same normalized spectral ground overlap under a source-bound, candidate-blind anchor receipt. Even a valid `eta>1/32` only eliminates the displayed alternative; a rigorous identified-set calculation must optimize the full positive moment cone with the overlap floor and outward moment boxes, then show the resulting target bias fits within `C/R<=0.01`. The score-chain support gate is an independent requirement. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.
