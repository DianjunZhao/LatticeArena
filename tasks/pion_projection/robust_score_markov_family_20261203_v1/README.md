# Pion bounded block-risk: finite Markov persistence family

This is a synthetic calibration extension for the separate estimand E[L_local-L_candidate], where each block loss lies in [0,1]. It does not replace the v1 risk ratio and does not read PP/A4P, validation, confirmation or sealed data. The official physical score remains null.

## Rule

Freeze the finite persistence family rho in [0.0, 0.5, 0.9]. For every observed positive-state count K, compute the exact equal-tail interval for theta under each rho and return the hull of those intervals. If the true rho is one of the frozen values, the hull contains the interval built under the true rho for every K. Thus its coverage is at least that known-rho interval's coverage; alpha is not divided by the number of rho candidates. The three predeclared risk cells still receive alpha_risk/3 = 0.01333333 each, with alpha_reference=0.01 held for a future reference-family event.

This guarantee is conditional on membership in the finite family. It does not cover every rho in [0,0.9]. The off-family rho=0.7 result is displayed as a descriptive sensitivity only and its guaranteed lower bound is null, even if its observed exact-law coverage looks high.

![Finite-rho family exact and holdout coverage](finite_rho_family_coverage.png)

The left panel compares exact-law family-hull coverage with iid-assumed intervals under the three family-member chains; markers show independent holdout coverage with 95% Wilson intervals. The middle panel shows the corresponding weighted-median width cost. The right panel gives the finite-family coverage argument and the off-grid boundary. Exact family coverage is rho=0.0: 1.00000, rho=0.5: 1.00000, rho=0.9: 1.00000; the wrong-iid values are 0.98976, 0.87324, 0.42526. Family widths are 1.8513, 1.8570, 1.7822; iid widths are 0.6206, 0.6238, 0.5806.

Denominators: risk cells 3/3/0/0; rho models 3/3/0/0; independent holdout panels 30000/30000/0/0; within-panel states 1920000/1920000/0/0; off-family sensitivity 1/1/0/0. Counts are planned/valid/failed/abstained. Holdout panels are independent across rows; Markov states remain dependent within each row.

The recipe assumes stationarity, the two-state transition parameterization already documented by the known-rho prototype, binary losses and float64 DP/root finding. It does not prove the physical block process lies in this finite set, calibrate the nonlinear v1 amplitude/refit pipeline, establish independent blocks, or give outward-rounded numerical certification. A physical use requires an independent dependence receipt that places the actual chain inside the frozen family, plus source/reviewer lineage and held-out calibration. Otherwise abstain and keep `physical_score=null`, `NOT_READY/UNCERTIFIED`, and sealed data closed.
