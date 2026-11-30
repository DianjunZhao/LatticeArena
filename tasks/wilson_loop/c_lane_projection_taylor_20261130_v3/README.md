# Wilson C-lane paired log-projection/Taylor interval diagnostic

**Constructed interval algebra and conditional Markov-radius diagnostic only. No Wilson loop files, sealed inputs, GPU, or QUDA were read.**

Corner order is `W25,W26,W35,W36` with `s=(-,+,+,-)`. A positive pilot `p` is fixed independently of the scored path and `g_i=s_i/p_i`, so `g dot p=0`. For `r_i=(mu_i-p_i)/p_i-log(mu_i/p_i)`, convexity gives `0<=r_i<=d_i`, where each `d_i` is the maximum at the two supplied mean-box endpoints. Thus the projection interval plus `[-sum_(s=+) d_i, sum_(s=-) d_i]` yields a Taylor interval. The helper intersects it with the ordinary monotone log-box interval.

|Scenario|Status|log-box|projection + Taylor|intersection|summary inputs P/V/F/A|
|---|---|---|---|---|---|
|positive_mean_box_same_path|CONDITIONAL_PROJECTION_LOGBOX_INTERSECTION|[-0.0528709965291685, 0.10689779497671249]|[0.02434245949068511, 0.02950728105296191]|[0.02434245949068511, 0.02950728105296191]|6/6/0/0|
|common_mode_amplitude_shift|CONDITIONAL_PROJECTION_LOGBOX_INTERSECTION|[-0.4290232314303611, -0.2609644237777892]|[-0.36831914095941026, -0.32215451400160594]|[-0.36831914095941026, -0.32215451400160594]|6/6/0/0|
|pilot_selected_on_score_path|ABSTAIN_PILOT_NOT_INDEPENDENT|None|None|None|6/6/0/0|
|projection_uses_different_saved_ids|ABSTAIN_PATH_ID_MISMATCH|None|None|None|6/0/0/6|
|nonpositive_loop_mean_lower_bound|ABSTAIN_NONPOSITIVE_LOOP_LCB|None|None|None|6/6/0/0|
|subnormal_pilot_numeric_range|ABSTAIN_PILOT_NUMERIC_RANGE|None|None|None|6/6/0/0|
|same_path_u2_variance_event|CONDITIONAL_PROJECTION_LOGBOX_INTERSECTION|[-0.4290232314303611, -0.2609644237777892]|[-0.3692833920169325, -0.3212725567704887]|[-0.3692833920169325, -0.3212725567704887]|6/6/0/0|
|inconsistent_projected_moments|ABSTAIN_PROJECTED_MOMENT_INCONSISTENT|None|None|None|6/0/0/6|

## Text flow

`same saved path -> four positive Markov mean boxes + signed projection interval + U2 event -> fixed independent pilot -> d_i Taylor remainders -> log-box ∩ projection interval -> compare with MBB hull; missing/misaligned receipt => ABSTAIN`

The equal six-event ledger is `alpha_C=0.025`, one full-path `TV=0.001`, stationary alpha `0.024`, or `0.004` two-sided total per event (`0.002` per tail if needed). On the sixth U2 event, `Var_pi(f)<=E_pi(f^2)<=U2`; the corrected Bernstein radius increases monotonically with its variance bound, so this event can tighten the projection interval even when both summaries use the same path. The report's assumed `gamma_ps=1` and million-block moment row are constructed inputs, not coverage evidence. Hash-shaped labels do not authenticate bytes.

The subnormal-pilot negative control returns `ABSTAIN_PILOT_NUMERIC_RANGE`, before any NaN/Inf interval can be reported. A second-moment sample below the squared sample mean returns `ABSTAIN_PROJECTED_MOMENT_INCONSISTENT`; impossible moment inputs cannot enter the event-inclusion route. The candidate cannot replace the finite-T Creutz primary, MBB `L={2,5,10}` coverage calibration, or the `0.02` precision gate. C remains `NOT_READY/UNCERTIFIED`, physical denominator `1/0/0/1`, and `physical_score=null`.
