# C-lane active-face versus affine B&B fixed-seed stress

**Synthetic CPU method stress only.** The finite-$T$ Creutz estimand is unchanged. No production, sealed, confirmation, raw gauge, or external ensemble data were read; Wilson remains `NOT_READY/UNCERTIFIED`, `physical_score=null`.

## Design

Three fixed seeds `(20261201, 20261202, 20261203)` each generate 24 positive boxes (total 72) spanning lower means from `1e-4` to `0.9`, relative box widths from `1e-5` to about `0.63`, and projection slabs between `1e-5` and about `0.50` of each box's total signed projection span. Slab endpoints are expanded with `nextafter`. Five named controls add an exact projection corner, a balanced degenerate ray, a single-free-coordinate face, an empty slab, and a zero-subdivision budget. Every feasible random box has a constructed interior witness.

Each feasible case is evaluated by the exact-rational active-face/KKT enumerator and independently by affine-intersection interval branch-and-bound with tolerance `0.03`, precision 80 decimal digits, and at most 300 subdivisions. A pass means the active-face objective interval is contained in the returned B&B global enclosure to `1e-10`; budget-limited B&B results remain outer enclosures and are counted separately by status. The infeasible negative control correctly abstains.

## Results

Scenario denominator: **planned / valid / failed / abstained = 77 / 76 / 0 / 1**. B&B status counts: `{"ABSTAIN_EMPTY_BOX_PROJECTION_INTERSECTION": 1, "ABSTAIN_SUBDIVISION_BUDGET": 1, "CONDITIONAL_INTERVAL_BNB_EXTREMA": 75}`. Total subdivisions: **446**. The plot compares active-face versus B&B enclosure widths and marks budget-limited cases.

![Active-face and affine B&B interval widths across stress boxes](active_face_vs_affine_bnb_stress.png)

```text
seeded positive mean boxes -> exact dyadic box/slab -> active-face/KKT candidates
  -> independent affine B&B enclosure -> candidate containment and budget ledger
  -> infeasible/budget controls abstain or retain outer intervals -> production gate unchanged
```

This finite stress checks specific scale/boundary cases only. It does not prove the algorithms for all real boxes, establish statistical coverage for the frozen six-event MBB, verify the producer's source chain, or provide q/thermal/mixed contamination bounds. The physical receipt denominator remains `1/0/0/1`; sealed inputs stay closed.
