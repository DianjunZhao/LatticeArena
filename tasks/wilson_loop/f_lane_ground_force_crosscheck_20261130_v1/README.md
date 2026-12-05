# Wilson F-lane ground-state force cross-check

**Constructed positive-spectrum CPU diagnostic only. No Wilson loops, matched `N_t=16/32` matrices, sealed inputs, GPU, or QUDA were read.**

Primary finite-T corner order is `('W25', 'W26', 'W35', 'W36')` with signs `(-,+,+,-)`, corresponding to `chi=log W35+log W26-log W36-log W25`. Under a common positive spectrum, `A0(R)` cancels and the exact ground-state Creutz stencil is `U0(3)-U0(2)=0.130000`.

For each corner with `0<=rho<=q_U` and thermal ratio `0<=u<=u_U<1`, the log contamination is bounded by `b=log(1+q_U)-log(1-u_U)`. The signed rectangle is `chi_T-f0 in [-b25-b36, b26+b35]`; hence a finite-T interval `[L,U]` gives the ground-state cross-check `[L-(b26+b35), U+(b25+b36)]`.

|Scenario|Result|finite-T chi / diagnostic|ground-force interval / consequence|
|---|---|---:|---|
|positive matched spectrum|CONDITIONAL_GROUND_FORCE_CROSSCHECK|0.129800|[0.12438419948619406, 0.13561538144622534]|
|time-dependent A0 negative control|MODEL_ASSUMPTION_VIOLATION_EXPOSED|0.149803; bias=0.019803|contains truth=False|
|wrong stencil|ABSTAIN_WRONG_STENCIL_ORDER|not evaluated|abstain before log propagation|
|mixed kernel|ABSTAIN_ESTIMATOR_OR_PATH_MISMATCH|not evaluated|abstain before interval propagation|
|nonpositive corner|ABSTAIN_NONPOSITIVE_TRACE_CORNER|not evaluated|abstain before log|

Illustrative budget only: with `f_L=0.73`, total tolerance `10%`, statistical `5%`, model `1%`, and other contamination `1%`, the signed-correction envelope leaves slack `0.017085`. These are constructed inputs, not the physical F-lane budget or a GO result.

Text flow: `matched positive corners + fixed (-,+,+,-) stencil -> same kernel/trace/path/estimator and Nt=(16,32) check -> estimator-matched q_U/u_U -> signed contamination rectangle -> expand finite-T interval -> compare with independent joint-fit interval and force-budget remainder -> cross-check only; missing receipt => ABSTAIN`.

The function only propagates caller-supplied intervals and compares metadata. SHA-shaped IDs do not prove the underlying raw bytes, simultaneous coverage, ground-state model, overlap, thermal bound, positive reference force, or review. The finite-T Creutz observable and ground-state static force remain separate estimands. Wilson C/F stay `NOT_READY/UNCERTIFIED`, F stays `GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.
