# Wilson F transition chart-status handoff

**Classification:** deterministic CPU software fixture only. It checks status propagation from an open fit-summary-shaped input; it does not generate Wilson data, run a fit, or establish a physical overlap bound.

![Transition-level chart status](transition_chart_status.png)

## Flow

`immutable fixture bytes -> strict manifest / fit / contract validation -> enumerate each (R,m,n) overlap vector -> encode fixed, global-pivot and hybrid coordinates -> preserve IN_BOUNDS / OUT_OF_BOUNDS / NOT_EVALUABLE -> independently compute 24 q/h/x cells`.

Each transition table row is one complete three-operator overlap vector. Bounds are the existing paired CPU chart bounds: log pivot amplitude in `[-12,4]`, and each non-pivot real/imaginary coordinate in `[-5,5]`. These bounds describe optimizer coordinates only; they are not a physical overlap floor or a contamination bound.

| Chart | In bounds | Out of bounds | Not evaluable |
|---|---:|---:|---:|
| Fixed operator 0 | 15 | 3 | 0 |
| Global largest pivot | 17 | 1 | 0 |
| Hybrid fallback | 16 | 2 | 0 |

In this deliberately small fixture, one fixed-chart failure is rescued by the largest-pivot chart and hybrid fallback; a second transition has all components below the log-amplitude bound; a third has a large non-pivot component that the global pivot chart can encode while hybrid retains operator 0 and remains out of bounds. This demonstrates distinct statuses and a limitation of the current hybrid trigger; it is not a comparative performance claim.

The q/h/x reader still evaluates **24/24** cells. Authorized production measurements are **0**; the F certification gate remains **0/1**. All 18 transition rows are in `transition_chart_status.csv`; captured fixture inputs and SHA-256 receipts are retained alongside this report.

No production or sealed Wilson bytes, GPU, or QUDA were accessed. The transition statuses do not prove exporter conventions, optimizer convergence, statistical coverage, overlap calibration, matched-`Nt=32` thermal/mixed contamination bounds, force units, independent review, or authorization. Wilson C finite-`T` Creutz and F ground-state static force remain separate and `NOT_READY/UNCERTIFIED`; F remains `GROUND_STATE_FORCE_UNCERTIFIED` and `physical_score=null`.
