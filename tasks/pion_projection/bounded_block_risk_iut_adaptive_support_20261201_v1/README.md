# Pion target-adaptive support IUT diagnostic

**Deterministic synthetic CPU method diagnostic.** It uses no physical chain, anchor/reference measurements, sealed input, GPU, or coverage experiment. The score route is opt-in and is not connected to the production evidence adapter.

For normalized target `t=(m-L)/(U-L)`, valid scores satisfy `|s(m)|<=M(t)=max(t^2,(1-t)^2)` when the prediction domain is no wider than `R`. Planned failures remain at score `-1`. The map `z=(s+(1-M)/2)/lambda`, with `lambda=(1+M)/2`, embeds the entire planned support `[-1,M]` into `[-1,1]`. Transforming the family-one Markov LCB back to score units gives `L_s=mean(s)-lambda*(radius+2*TV)-C`, where the anchor/common-bias shift `C` stays unscaled.

The fixture uses `4000` planned blocks, three identical comparisons, `reference=3.0`, `candidate=1.55`, `gamma_ps=0.2`, `alpha_score=0.04`, and `TV=0.001`. At `m=1.55`, every valid score reaches the best-case support ceiling `M=0.25`, but the adaptive LCB is `0.04873557`, below the strict `0.05` gate; the fixed-support LCB is `-0.07202309`. Adding 1% planned failures lowers the LCB further. This is consistent with the separate analytic stop bound and shows the rescaling does not by itself close the N=4000 midpoint power gap.

![Target-adaptive and fixed-support lower bounds](adaptive_vs_fixed_support.png)

Text flow: `freeze M(t), lambda(t), source map, and failure=-1 -> validate target-set coverage and target-domain policy -> evaluate family-one bound at interval endpoints -> map radius/TV back by lambda, keep anchor shift in raw units -> use concavity for interval minimum -> joint IUT pass/abstain only`. The target set may depend on the score chain under the existing pointwise IUT argument, provided its marginal coverage receipt and the fixed true-target null logic are valid.

Tests verify the affine map, the exact placement of failed planned blocks, receipt syntax, domain abstention, and that a dense pointwise grid lies above the endpoint chord. The plotted curve is descriptive only and does not claim uniform confidence coverage.

Next: obtain independent review of the score-map receipt contract and finite-plan estimand; if accepted, add a separate evidence-adapter route with target schedule/source hashes and blinded synthetic calibration under the frozen alpha ledger. Compare coverage and power with the existing fixed-support route. Never activate it based only on this best-case toy; source/anchor/reference/dependence receipts remain prerequisites. Pion stays `NOT_READY/UNCERTIFIED`, physical denominator `1/0/0/1`, and `physical_score=null`.

See `protocol.json`, `summary.json`, `target_profile.csv`, and `artifact_hashes.json` for exact values and hashes.
