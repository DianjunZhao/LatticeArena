# Target-adaptive IUT: two-state Markov calibration screen

This synthetic two-state Markov calibration screen tests the CPU prototype under six scenarios. It does not read gauge, propagator, anchor, validation, or sealed inputs and does not create a physical score.

![False release, power, and penalty decomposition](markov_null_power_and_penalties.png)

## Frozen construction

- `20,000` planned blocks and `2,500` replicates per scenario; seed `20261202137`.
- Each comparison is a reversible two-state chain. At the fixed target `m*=1.55`, its score is `+0.25` or `-0.25`; stationary probabilities set the requested null means `.05` or alternative mean `.09`.
- The transition eigenvalue is `rho=.5`, giving exact `gamma_ps=1-rho^2=.75`; `rho=0` is an IID control. For the nonstationary cells, a pre-burn-in TV displacement `.02` after two transitions contracts to the scored-path bound `.005`.
- `A*` is selected using the first state of the first comparison. Covered intervals contain `m*`; the negative control deliberately moves it to `[.1,.2]` with probability `.009`.
- The pointwise alpha ledger is `.04` score plus `.01` anchor; with post-burn-in TV `.005`, stationary alpha is `.035` for a family-one fixed-target test. The common-bias shift `.002` and the finite-plan mean penalty `2*TV` stay in original score units.
- At `m*`, the transformed scores are `(0.2, 1.0)` for the two states. Therefore the exact synthetic nonstationary finite-plan mean shift is `0.8*TV*(1-rho^N)/(N*(1-rho))` on the transformed scale; the report compares it with the conservative `2*TV` bound (mapped back by `lambda` for raw scores). `binding_manifest.json` canonically binds source SHA, scenario/config IDs, ordered block-ID hash, seed, and the score schedule; this checks schema sensitivity only, not receipt authenticity.

## Decision rule

At each target endpoint, the adaptive route uses

```text
M(t)=max(t^2,(1-t)^2), lambda=(1+M)/2
z=(s+(1-M)/2)/lambda; failed planned blocks remain -1
LCB_adaptive = mean(s) - lambda*(radius + 2*TV) - C
LCB_fixed    = mean(s) - radius - 2*TV - C
```

The target interval is released only when all three comparator decisions pass at both endpoints. Since the raw-score LCB is concave in the target, endpoint checks implement the prototype's interval decision. The target-set coverage probability is recorded separately; the miss negative control illustrates how an uncovered target can permit release without contradicting the pointwise score bound.

## Interpretation and limits

`scenario_results.csv` records Wilson 95% Monte Carlo intervals, target-set coverage counts, the exact two-state gap, the Markov radius, adaptive/fixed penalties, exact versus worst-case finite-plan TV shifts, and planned/valid/failed/abstained denominators. `summary.json` stores the full row-level result. The rates are a finite synthetic screen, not proof that a real block chain has the stated gap, burn-in TV, fixed score schedule, or target-set coverage. Even a passing null screen would not certify the route. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs stay closed.

Text flow: `known two-state transition matrix + fixed score maps -> exact gap / initial TV -> Eq. (3.26) family-one LCB -> adaptive and fixed endpoint IUT -> Monte Carlo false-release/power + target coverage -> synthetic diagnostic only`.
