"""Finite-precision low-state overlap visibility for the T=16 folded PP anchor.

This is a data-free analytic sensitivity diagnostic. It does not read or infer
physical correlators, anchor receipts, sealed splits, or production scores.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import shutil
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


TASK = Path(__file__).resolve().parent
CONTRACT = TASK / "bounded_block_risk_contract_v1.json"
DEFAULT_OUT = TASK / "anchor_finite_precision_overlap_20261201_v1"
SCHEMA = "pion-anchor-finite-precision-overlap-v1"
T_EXTENT = 16
SUPPORT = (0.1, 3.0)
TIME_SETS = {
    "effective_mass_t4": (3, 4, 5),
    "anchor_C2_to_C6": (2, 3, 4, 5, 6),
    "all_folded_interior": tuple(range(1, 9)),
}
BASE_MASSES = (0.25, 0.5, 0.9, 1.5)
HALF_WIDTHS = (1e-5, 1e-4, 1e-3, 1e-2, 1e-1)


def kernel(t: int, mass: float) -> float:
    """Periodic folded-PP kernel normalized to its t=4 value."""
    if type(t) is not int or not 0 <= t <= T_EXTENT // 2:
        raise ValueError("t must be an integer in [0, 8]")
    if not math.isfinite(mass) or not SUPPORT[0] <= mass <= SUPPORT[1]:
        raise ValueError("mass is outside the frozen [0.1, 3.0] support")
    return math.cosh(mass * (T_EXTENT / 2 - t)) / math.cosh(mass * 4)


def hiding_overlap_ceiling(base_mass: float, low_mass: float,
                           times: tuple[int, ...], half_width: float,
                           slack_fraction: float = 1.0) -> tuple[float, float]:
    """Largest added t=4-normalized low-state weight hidden in a centered box.

    The baseline is a one-state spectrum at base_mass. The low state is mixed
    with t=4-normalized weight epsilon. `slack_fraction` multiplies each
    coordinate's declared half-width; one means the baseline sits at box
    center, and a smaller value models an interior baseline with less slack.
    """
    if not (0 < half_width and 0 < slack_fraction <= 1):
        raise ValueError("half_width must be positive and slack_fraction in (0,1]")
    if not (SUPPORT[0] <= low_mass < base_mass <= SUPPORT[1]):
        raise ValueError("require supported low_mass < base_mass")
    diffs = [abs(kernel(t, low_mass) - kernel(t, base_mass)) for t in times]
    max_abs_shift_unit_weight = max(diffs, default=0.0)
    if max_abs_shift_unit_weight == 0.0:
        return 1.0, 0.0
    ceiling = min(1.0, slack_fraction * half_width / max_abs_shift_unit_weight)
    return ceiling, max_abs_shift_unit_weight


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True,
                               allow_nan=False) + "\n", encoding="utf-8")


def _plot(path: Path, low_grid: np.ndarray) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 5.0), constrained_layout=True)
    base_mass = 0.5
    half_width = 1e-3
    style = {
        "effective_mass_t4": ("#d95f02", "t=3,4,5"),
        "anchor_C2_to_C6": ("#1b9e77", "t=2,...,6"),
        "all_folded_interior": ("#7570b3", "t=1,...,8"),
    }
    for key, times in TIME_SETS.items():
        color, label = style[key]
        values = [hiding_overlap_ceiling(base_mass, float(low), times,
                                         half_width)[0]
                  for low in low_grid]
        axes[0].plot(low_grid, values, color=color, label=label, linewidth=2)
    axes[0].set_yscale("log")
    axes[0].set_xlabel(r"inserted lower-state energy $E_{low}$ ($a_t m_\pi$)")
    axes[0].set_ylabel(r"largest hidden $t=4$ weight $\epsilon_{hide}$")
    axes[0].set_title(rf"Centered box, $h_t=10^{{-3}}$, baseline $E_0={base_mass}$")
    axes[0].grid(True, which="both", alpha=0.25)
    axes[0].legend(fontsize=8)

    selected_low = (0.1, 0.3, 0.44)
    widths = np.logspace(-6, -1, 100)
    for index, low in enumerate(selected_low):
        values = [hiding_overlap_ceiling(base_mass, low,
                                         TIME_SETS["anchor_C2_to_C6"],
                                         float(width))[0]
                  for width in widths]
        axes[1].plot(widths, values, linewidth=2,
                     label=rf"$E_{{low}}={low:.2f}$, gap={base_mass-low:.2f}")
    axes[1].plot(widths, widths, color="#555555", linestyle=":", linewidth=1.3,
                 label=r"$\epsilon=h$ reference")
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_xlabel(r"common normalized-correlator half-width $h$")
    axes[1].set_ylabel(r"largest hidden $t=4$ weight $\epsilon_{hide}$")
    axes[1].set_title("Finite-time anchor window: low-state witness threshold")
    axes[1].grid(True, which="both", alpha=0.25)
    axes[1].legend(fontsize=7.8)
    fig.suptitle(r"A finite outward box can hide an arbitrarily weak lower state "
                 r"when no overlap floor is certified", fontsize=12)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: Path) -> dict[str, Any]:
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing report directory: {output}")
    contract = json.loads(CONTRACT.read_text(encoding="utf-8"))
    protocol = contract["selected_protocol"]
    support = tuple(protocol["score"]["prediction_domain"])
    if support != SUPPORT:
        raise ValueError(f"contract support drifted: expected {SUPPORT}, found {support}")
    r = float(protocol["score"]["R"])
    c_over_r = float(protocol["anchor_design"]["common_bias_bound_C_max_over_R"])
    two_c = 2.0 * c_over_r * r

    output.mkdir(parents=True)
    snapshot = output / "source_snapshot"
    snapshot.mkdir()
    shutil.copy2(Path(__file__), snapshot / Path(__file__).name)
    shutil.copy2(CONTRACT, snapshot / CONTRACT.name)

    low_grid = np.linspace(SUPPORT[0], 0.49, 80)
    rows: list[dict[str, Any]] = []
    for base_mass in BASE_MASSES:
        valid_lows = low_grid[low_grid < base_mass]
        for low_mass in valid_lows:
            for times_name, times in TIME_SETS.items():
                for h in HALF_WIDTHS:
                    eps, max_shift = hiding_overlap_ceiling(
                        base_mass, float(low_mass), times, h)
                    gap = base_mass - float(low_mass)
                    rows.append({
                        "base_mass_at_t4": base_mass,
                        "inserted_low_mass": float(low_mass),
                        "mass_gap": gap,
                        "times": times_name,
                        "times_used": ";".join(map(str, times)),
                        "normalized_box_halfwidth_each_coordinate": h,
                        "max_abs_feature_shift_for_unit_added_weight": max_shift,
                        "max_hidden_t4_normalized_low_state_weight": eps,
                        "mass_gap_exceeds_2C": gap > two_c,
                        "classification": "conditional_sensitivity_only",
                    })

    with (output / "threshold_grid.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    _plot(output / "overlap_visibility.png", low_grid)
    example_eps, example_shift = hiding_overlap_ceiling(
        0.5, 0.1, TIME_SETS["anchor_C2_to_C6"], 1e-3)
    scenario_count = len(rows)
    summary = {
        "schema": SCHEMA,
        "classification": "ANALYTIC_SENSITIVITY_ONLY",
        "inputs": {
            "T": T_EXTENT,
            "mass_support_a_t_m_pi": list(SUPPORT),
            "time_sets": {name: list(times) for name, times in TIME_SETS.items()},
            "baseline_masses": list(BASE_MASSES),
            "halfwidths_normalized_to_C4": list(HALF_WIDTHS),
        },
        "formula": {
            "folded_kernel_normalized_at_t4": "K_t(E)=cosh(E*(8-t))/cosh(4*E)",
            "correlator": "c_t=sum_n p_n*K_t(E_n), p_n>=0, sum_n p_n=1",
            "mixture": "p_epsilon=(1-epsilon)*p_base+epsilon*delta_E_low",
            "feature_shift": "c_epsilon(t)-c_base(t)=epsilon*(K_t(E_low)-c_base(t))",
            "centered_box_feasibility": "epsilon<=min_{t:D_t>0} h_t/|K_t(E_low)-c_base(t)|, capped at 1",
            "interior_box_feasibility": "replace h_t with coordinate slack h_t-|c_base(t)-box_center_t|",
        },
        "illustrative_case": {
            "baseline_mass": 0.5,
            "low_mass": 0.1,
            "times": list(TIME_SETS["anchor_C2_to_C6"]),
            "common_halfwidth": 1e-3,
            "max_unit_weight_feature_shift": example_shift,
            "hidden_low_state_weight_ceiling": example_eps,
            "ground_mass_gap_a_t_m_pi": 0.4,
            "frozen_2C_budget_a_t_m_pi": two_c,
            "gap_exceeds_2C": 0.4 > two_c,
        },
        "denominators": {
            "analytic_scenarios": {"planned": scenario_count, "valid": scenario_count,
                                    "failed": 0, "abstained": 0},
            "physical_anchor_or_correlator_receipts": {"planned": 1, "valid": 0,
                                                        "failed": 0, "abstained": 1},
        },
        "status": {
            "physical_score": None,
            "task": "NOT_READY/UNCERTIFIED",
            "sealed_data_access": "none",
            "gpu_quda_access": "none",
        },
        "limitations": [
            "All spectra and boxes are analytic scenarios, not measured correlators or confidence regions.",
            "The result is a feasible-witness screen; it does not solve the global spectral identified set.",
            "An overlap floor excludes only witnesses below that floor; other positive spectra may remain.",
            "The overlap epsilon is normalized by C_fold(4), matching the t=4 spectral weights in the existing moment diagnostics.",
            "The halfwidth must come from a simultaneous, dependence-calibrated source-bound receipt before the threshold can be used physically.",
        ],
    }
    _write_json(output / "summary.json", summary)

    readme = f"""# Pion finite-precision visibility of a lower spectral state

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
epsilon <= min_{{t:D_t>0}} s_t / |K_t(E_low)-c_base(t)|,
D_t = |K_t(E_low)-c_base(t)|.
```

The plotted centered-box case uses `s_t=h_t`. Any finite set of times with strictly positive slack admits a nonzero low-state weight; increasing the number of times can lower the admissible weight but does not make it identically zero. Thus finite precision alone cannot certify a ground-state overlap floor. A source-independent `eta` receipt, or a full set-valued analysis that retains these witnesses, is required before a scalar anchor map can claim a narrow target bridge.

The left panel scans the hidden `t=4` weight as `E_low` varies below an illustrative baseline `E_0=0.5`, at common normalized halfwidth `h=10^-3`, for the effective-mass triplet, the anchor `C2...C6` vector, and all folded interior times. The right panel shows the linear scaling of the witness threshold with box halfwidth for three illustrative lower energies. For example, at `E_0=0.5`, `E_low=0.1`, `C2...C6`, and `h=0.001`, the `0.4 a_t m_pi` mass-gap witness remains inside the centered box with `epsilon <= {example_eps:.8g}`; this gap exceeds the contract's `2C={two_c:.3f} a_t m_pi` width budget. These are not physical measurements or confidence limits.

![Finite precision admits lower-state witnesses at small positive overlap](overlap_visibility.png)

## Interpretation and next gate

This is a one-witness sensitivity screen, not a global moment-cone solution, coverage result, or proof that the physical box contains a lower state. Conversely, removing this witness with `eta` does not certify that all other spectra lie within `2C`. A physical next step requires: (1) a source-bound simultaneous outward box for the normalized folded `C2...C6` vector with dependence/TV coverage; (2) an independently reviewed lower bound on the ground-state weight in the same `C_fold(4)` normalization; and (3) a candidate-blind E-reference bridge. Convert that box and overlap receipt into the full identified set; if its diameter exceeds `2C=0.058 a_t m_pi`, retain `ABSTAIN/NOT_READY`.

Do not compare this `t=4`-normalized `epsilon` with a receipt using `C_fold(0)` weights unless the normalization conversion is explicitly propagated. The current task contract, alpha allocation, bounded block-risk estimand, and data-access boundary are unchanged.

## Reproduction and denominators

From the repository root:

```bash
python -m tasks.pion_projection.anchor_finite_precision_overlap_diagnostic \\
  --output tasks/pion_projection/anchor_finite_precision_overlap_20261201_v1
```

Scenario denominator: `{scenario_count}/{scenario_count}/0/0` (planned/valid/failed/abstained). Physical correlator and anchor receipts: `1/0/0/1`. The source snapshot, frozen contract, CSV, summary, image, and SHA-256 manifest are stored beside this report.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")

    manifest_entries = {}
    for path in sorted(output.rglob("*")):
        if path.is_file() and path.name != "artifact_hashes.json":
            manifest_entries[path.relative_to(output).as_posix()] = _sha(path)
    _write_json(output / "artifact_hashes.json", {
        "schema": f"{SCHEMA}-artifact-hashes-v1",
        "files": manifest_entries,
    })
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    summary = build(args.output)
    print(json.dumps({
        "report": str(args.output),
        "analytic_scenarios": summary["denominators"]["analytic_scenarios"],
        "illustrative_hidden_weight_ceiling": summary["illustrative_case"]["hidden_low_state_weight_ceiling"],
        "physical_status": summary["status"],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
