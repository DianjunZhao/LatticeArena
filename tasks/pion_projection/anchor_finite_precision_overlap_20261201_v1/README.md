# Pion finite-precision visibility of a lower spectral state

**Analytic sensitivity only.** The script uses the frozen `T=16`, folded-PP convention and the `[0.1,3.0]` support from the score contract. It reads no correlator bytes, anchor/reference receipts, sealed split, propagator cache, GPU, or QUDA data. The task remains `NOT_READY/UNCERTIFIED` with `physical_score=null`.

## Run scope

- **Goal:** quantify which t=4-normalized lower-state weights can remain inside a finite coordinatewise correlator box.
- **Inputs:** frozen folded-PP kernel/support and explicitly labelled analytic sensitivity grids only.
- **Deliverable:** a threshold CSV, two-panel figure, summary, source snapshot, and SHA-256 manifest.
- **Completion check:** every declared analytic case is accounted for and all manifest entries match; no physical receipt is promoted.

## Result

Write the positive folded correlator as `C_fold(t)=sum_n A_n cosh(E_n(8-t))`. After normalizing by `C_fold(4)`,

```text
c_t = C_fold(t)/C_fold(4) = sum_n p_n K_t(E_n)
K_t(E) = cosh(E(8-t))/cosh(4E)
p_n >= 0, sum_n p_n = 1.
```

The weights `p_n` are exactly the `t=4`-normalized spectral weights used by the existing overlap-floor diagnostics. Add a lower state `E_low` with weight `epsilon` to a baseline spectrum: `p_epsilon=(1-epsilon)p_base+epsilon delta_E_low`. Then

```text
c_epsilon(t)-c_base(t) = epsilon [K_t(E_low)-c_base(t)].
```

For a coordinatewise outward box centered on an interior baseline, with halfwidths `h_t` and available coordinate slacks `s_t`, the added state remains feasible whenever

```text
epsilon <= min_{t:D_t>0} s_t / |K_t(E_low)-c_base(t)|,
D_t = |K_t(E_low)-c_base(t)|.
```

The plotted centered-box case uses `s_t=h_t`. Any finite set of times with strictly positive slack admits a nonzero low-state weight; increasing the number of times can lower the admissible weight but does not make it identically zero. Thus finite precision alone cannot certify a ground-state overlap floor. A source-independent `eta` receipt, or a full set-valued analysis that retains these witnesses, is required before a scalar anchor map can claim a narrow target bridge.

The left panel scans the hidden `t=4` weight as `E_low` varies below an illustrative baseline `E_0=0.5`, at common normalized halfwidth `h=10^-3`, for the effective-mass triplet, the anchor `C2...C6` vector, and all folded interior times. The right panel shows the linear scaling of the witness threshold with box halfwidth for three illustrative lower energies. For example, at `E_0=0.5`, `E_low=0.1`, `C2...C6`, and `h=0.001`, the `0.4 a_t m_pi` mass-gap witness remains inside the centered box with `epsilon <= 0.00063313466`; this gap exceeds the contract's `2C=0.058 a_t m_pi` width budget. These are not physical measurements or confidence limits.

![Finite precision admits lower-state witnesses at small positive overlap](overlap_visibility.png)

## Interpretation and next gate

This is a one-witness sensitivity screen, not a global moment-cone solution, coverage result, or proof that the physical box contains a lower state. Conversely, removing this witness with `eta` does not certify that all other spectra lie within `2C`. A physical next step requires: (1) a source-bound simultaneous outward box for the normalized folded `C2...C6` vector with dependence/TV coverage; (2) an independently reviewed lower bound on the ground-state weight in the same `C_fold(4)` normalization; and (3) a candidate-blind E-reference bridge. Convert that box and overlap receipt into the full identified set; if its diameter exceeds `2C=0.058 a_t m_pi`, retain `ABSTAIN/NOT_READY`.

Do not compare this `t=4`-normalized `epsilon` with a receipt using `C_fold(0)` weights unless the normalization conversion is explicitly propagated. The current task contract, alpha allocation, bounded block-risk estimand, and data-access boundary are unchanged.

## Reproduction and denominators

From the repository root:

```bash
python -m tasks.pion_projection.anchor_finite_precision_overlap_diagnostic \
  --output tasks/pion_projection/anchor_finite_precision_overlap_20261201_v1
```

Scenario denominator: `4065/4065/0/0` (planned/valid/failed/abstained). Physical correlator and anchor receipts: `1/0/0/1`. The source snapshot, frozen contract, CSV, summary, image, and SHA-256 manifest are stored beside this report.
