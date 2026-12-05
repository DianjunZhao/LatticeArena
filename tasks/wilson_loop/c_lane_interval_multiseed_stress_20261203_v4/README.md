# C-lane active-face versus affine B&B fixed-seed stress

**Synthetic CPU method stress only.** The finite-$T$ Creutz estimand is unchanged. No production, sealed, confirmation, raw gauge, or external ensemble data were read; Wilson remains `NOT_READY/UNCERTIFIED`, `physical_score=null`.

## Design

Three fixed seeds `(20261201, 20261202, 20261203)` each generate 24 positive boxes (total 72) spanning lower means from `1e-4` to `0.9`, relative box widths from `1e-5` to about `0.63`, and projection slabs between `1e-5` and about `0.50` of each box's total signed projection span. Slab endpoints are expanded with `nextafter`. Each seed also generates 8 separate coefficient-perturbation cases (total 24): the sign pattern remains `[-,+,+,-]`, while each absolute coefficient is independently drawn from `[3,5]`. Per-case coefficients are saved for audit. These inputs stress directional sensitivity only and leave the frozen physical projection `g=(-4,4,4,-4)` unchanged. Eight controls add a rounded projection corner, an exactly tangent dyadic slab face, a balanced degenerate ray, a single-free-coordinate face, positive means near `1e-300`, positive subnormal means down to `5e-324`, an empty slab, and a zero-subdivision budget. Every feasible random box has a constructed interior witness.

Each case is evaluated by the exact-dyadic active-face/KKT enumerator and independently by affine-intersection interval branch-and-bound with tolerance `0.03`, precision 80 decimal digits, and at most 300 subdivisions. A pass means the active-face objective interval is contained in the returned B&B global enclosure to `1e-10`. Normal-range active-face candidates are also recomputed via Python `Decimal.ln()` at 120 digits and compared with their intervals; each constructed witness is checked for exact dyadic feasibility and reevaluated in high precision against the B&B global enclosure. For the subnormal control, exact KKT coordinates are internally rational but the active-face API serializes them as float; candidate point checks are therefore explicitly counted as unresolved rather than comparing a rounded point to an exact-point interval. These are independent point-value cross-checks, not outward interval proofs. Budget-limited B&B results remain outer enclosures and are counted separately by status. The infeasible negative control correctly abstains.

## Results

Scenario denominator: **planned / valid / failed / abstained = 104 / 103 / 0 / 1**. B&B status counts: `{"ABSTAIN_EMPTY_BOX_PROJECTION_INTERSECTION": 1, "ABSTAIN_SUBDIVISION_BUDGET": 1, "CONDITIONAL_INTERVAL_BNB_EXTREMA": 102}`. Total subdivisions: **623**. The 120-digit audit checked **1673** normal-range active candidates with **0** interval escapes; **8** subnormal candidate points are unresolved because exact KKT fractions are float-serialized by the active-face API. It independently checked **103** exact-dyadic feasible witnesses. The plot compares active-face versus B&B enclosure widths and marks budget-limited cases.

![Active-face and affine B&B interval widths across stress boxes](active_face_vs_affine_bnb_stress.png)

```text
seeded positive mean boxes -> exact dyadic box/slab -> active-face/KKT candidates
  -> affine B&B outer enclosure -> 120-digit Decimal point audit of candidates/witnesses
  -> candidate containment and budget ledger
  -> infeasible/budget controls abstain or retain outer intervals -> production gate unchanged
```

This finite stress checks specific scale/boundary cases only. It does not prove the algorithms for all real boxes, establish statistical coverage for the frozen six-event MBB, verify the producer's source chain, or provide q/thermal/mixed contamination bounds. The physical receipt denominator remains `1/0/0/1`; sealed inputs stay closed.
