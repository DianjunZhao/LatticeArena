# Wilson two-lane synthetic end-to-end reader diagnostic

**Classification: SYNTHETIC / NOT PRODUCTION.** This run uses the retained test fixtures with seed 20261125 for C. It does not authenticate reviewer identity, chain independence, production coverage, or physical operator conventions.

![Lane denominators](lane_denominators.png)

## Separate text flows

- **Finite-T Creutz C lane:** fixed C contract -> manifest + loop map + 12 paired synthetic configurations -> immutable snapshot hash checks -> recompute loop means and paired circular-block interval -> reconcile saved interval and finite-precision receipt -> evidence gate remains draft/uncertified. Reader status `ARRAY_REDUCED_NOT_CERTIFIED`; gate `DRAFT_PENDING_TASK_VALIDATION`. The estimand remains finite-T, with dimensionless Creutz ratio.
- **Absolute ground-state force F lane:** six route-bound force summaries + frozen plan + synthetic matched Nt=16/32 3x3 matrices -> derive spectral q lower constraints -> replay q/h/x and non-qhx budget declarations -> compute paired identity/stout positive-reference lower endpoint -> enforce force error budget and production gate -> keep uncertified. Reader status `F_SUMMARY_READ_NOT_CERTIFIED`; gate `DRAFT_PENDING_TASK_VALIDATION`. The force unit is `a_s*a_t*F`.

The gates remain separate. The image labels show valid/planned entries, while exact failed and abstained fields are in `summary.json`. C recomputes its interval from captured loop bytes. F checks route/source binding, matched matrix schema, q/h/x and force-budget arithmetic; its declared bootstrap counts are synthetic receipt fields and are not regenerated here. The negative control removes one F summary route and must abstain at 5/6 valid, 0 failed, 1 abstained. The fixture's apparent positive force bridge is not a physical lower bound.

No production gate was closed; `physical_score` remains null. See `manifest.json` for source and input SHA-256 values.
