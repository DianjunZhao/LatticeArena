# Conditional gap/overlap force screen

**Classification:** `CONDITIONAL_POSITIVE_SPECTRUM_EFFECTIVE_ENERGY_SCREEN_NOT_PHYSICAL_RECEIPT`. The inputs are a deterministic positive one-excited-state toy. No Wilson measurement, sealed split, GPU, or QUDA data were read; `physical_score=null`.

## Relationship to the current F-lane primary

The current F-lane primary is the **absolute stout ground-state discrete static force**. In a shared transfer matrix, the ground-state energy at each R is common to all interpolating operators, so the ground-state stout-minus-identity force difference is identically zero. This legacy positive-spectrum screen therefore treats the finite-time stout-minus-identity effective-energy contrast only as a comparison diagnostic. Its conditional absolute-force interval and the preceding witness about two spectra with different absolute forces are relevant mathematical illustrations, but they are not production receipts or calibration of the current multi-state joint-fit estimator.

This screen keeps the quantities separate: it gives a conditional interval for the absolute force, reports the exact shared-spectrum ground-force contrast as zero, and bounds the finite-time effective-energy contrast's excited-state bias. The contrast bias bound is **not** a validated bound for the repository's multi-state joint-fit estimator and does not replace the absolute-force primary q/h/x/model budget.

## Formula and conditions

For positive forward spectral weights, write `C_k,R(T)=A0_k,R exp(-E0(R) T) [1+rho_k,R(T)]`, where `rho(T)=sum_n r_n exp(-Delta_n T)`. If the external conditions `sum_n r_n <= Q_max` and `Delta_n >= Delta_min` hold for each kernel/radius, then:

```text
0 <= E_eff,k,R(T)-E0(R)
  = log[(1+rho(T))/(1+rho(T+1))]
  <= log1p(Q_max exp(-Delta_min T)) = b_k,R(T)
E0(R) in intersection_{k,T} [E_eff,k,R(T)-b_k,R(T), E_eff,k,R(T)]
F_abs in [L_E0(R=3)-U_E0(R=2), U_E0(R=3)-L_E0(R=2)] / DeltaR
|F_eff,stout-F_eff,identity| <= sum_{k in {stout,identity}, R in {2,3}} b_k,R(5)
```

The interval is invariant under a common additive static-energy subtraction; it does not assume `E0>=0`. The `Q_max` and `Delta_min` values remain assumptions until independently bounded from an authorized spectrum receipt. No Monte Carlo coverage is claimed.

## Toy screen result

The fixture uses shared `E0(R=2,3)=(-0.250,-0.050)`, giving absolute force `0.200` and exact stout-minus-identity ground-force difference `0`. Kernel/radius overlap ratios range from `0.08` to `0.20`; gaps range from `0.25` to `0.45`. With display assumptions `Q_max=0.25`, `Delta_min=0.20`, the conditional absolute-force interval is `[0.128243, 0.267936]` and contains the toy truth.
At T=5 the finite-time effective-energy contrast is `-0.008225` while the true shared-spectrum contrast is zero. Its observed absolute toy bias is `0.008225`, or `4.11x` the budget. The four-corner conditional bias bound is `0.351933`. Against the toy exact reference-force lower value `0.200`, the one-percent model-truncation budget is `0.002000`; the conservative bound is `176.0x` that limit and therefore does not pass this toy screen.

![Conditional force interval and Q/gap budget screen](conditional_force_envelope.png)

The deterministic grid has 3721 planned `(Q_max, Delta_min)` points. The toy premises hold at 495 points; all such points cover the toy absolute force, and 0 meet the one-percent proxy-bias budget. This is algebraic sensitivity, not a statistical coverage rate.

## Limits and handoff

This result connects the scalar `Q exp(-Delta_min T)` envelope in `ground_state_bound.py` to effective-energy intervals and to the sum of four kernel/radius proxy-bias terms. The `spectral_q_bound_reader.py` supplies a different, fit-receipt-dependent sum over statewise overlap-ratio and gap bounds; its successful parsing remains conditional, not proof that the bounds have coverage. Neither route validates the multi-state joint-fit estimator, finite-Nt thermal/mixed contributions, omitted-state coverage, or the selected physical force contrast.

For a production advance, the independent receipt must establish each stout/radius `Q_max` and `Delta_min`, their simultaneous coverage, the positive force-scale lower bound, and the shared transfer-spectrum convention needed by the absolute-force primary budget. Any stout-minus-identity effective-energy contrast remains a separate consistency diagnostic. An estimator-specific bridge must compare the actual joint-fit absolute force with this conservative proxy on disjoint calibration inputs. Until then keep both Wilson lanes `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, and `physical_score=null`; sealed inputs remain closed.

## Reproduction

Run from the repository root: `python -m tasks.wilson_loop.f_lane_gap_overlap_force_screen`. The output directory is no-clobber. `protocol.json`, `conditional_gap_overlap_grid.csv`, `summary.json`, the figure, and `source_snapshot/` bind the assumptions and source bytes. The synthetic denominator is 4/4/0/0 kernel-radius corners; the parameter-grid denominator is 3,721 deterministic cells.
