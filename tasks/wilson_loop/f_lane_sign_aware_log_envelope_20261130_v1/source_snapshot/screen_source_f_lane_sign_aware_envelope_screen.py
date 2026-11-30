"""Plot the conditional sign-aware four-corner F-lane log envelope.

This deterministic algebra screen reads method contracts only. It does not
load gauge configurations, production correlators, sealed data, GPU or QUDA.
"""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.wilson_loop.force_budget import (
    COMPONENT_FRACTIONS,
    propagate_absolute_force_budget,
    uniform_absolute_loop_cap,
)
from tasks.wilson_loop.f_lane_sign_aware_envelope import (
    CORNER_ORDER,
    CORNER_SIGNS,
    propagate_sign_aware_absolute_force_budget,
    uniform_sign_aware_loop_cap,
)


TASK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "f_lane_sign_aware_log_envelope_20261130_v1"
COMPONENTS = ("q", "h", "x")
SCALE_GRID = (0.25, 0.5, 1.0, 2.0)
CORNER_PATTERNS = {
    "uniform": (1.0, 1.0, 1.0, 1.0),
    "positive_heavy": (0.5, 1.0, 1.0, 0.5),
    "negative_heavy": (1.0, 0.5, 0.5, 1.0),
    "alternating": (1.0, 0.25, 0.75, 0.5),
    "one_negative_corner": (1.0, 0.0, 0.0, 0.0),
}
SOURCE_PATHS = {
    "sign_aware_helper": TASK_DIR / "f_lane_sign_aware_envelope.py",
    "legacy_force_budget": TASK_DIR / "force_budget.py",
    "lane_contract": TASK_DIR / "lane_contract_v2.json",
    "screen_source": Path(__file__),
}


def _json_bytes(value: Any) -> bytes:
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError("refusing to write an empty scenario table")
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _hash(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def _make_rows(component_fractions: dict[str, float]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for pattern_name, pattern in CORNER_PATTERNS.items():
        for scale in SCALE_GRID:
            bounds = {
                component: [component_fractions[component] * scale * weight
                            for weight in pattern]
                for component in COMPONENTS
            }
            old = propagate_absolute_force_budget(
                bounds, 1.0, model_truncation_bound=0.0,
                statistical_halfwidth=0.0, total_fraction=1.0,
            )
            candidate = propagate_sign_aware_absolute_force_budget(
                bounds, 1.0, model_truncation_bound=0.0,
                statistical_halfwidth=0.0, total_fraction=1.0,
            )
            rows.append({
                "scenario": pattern_name,
                "scale_of_contract_caps": scale,
                "corner_pattern_W36_W35_W26_W25": json.dumps(pattern),
                "planned_corners": 4,
                "legacy_q_radius": old["component_force_bounds"]["q"],
                "sign_q_radius": candidate["component_relative_absolute_radii"]["q"],
                "legacy_h_radius": old["component_force_bounds"]["h"],
                "sign_h_radius": candidate["component_relative_absolute_radii"]["h"],
                "legacy_x_radius": old["component_force_bounds"]["x"],
                "sign_x_radius": candidate["component_relative_absolute_radii"]["x"],
                "legacy_factorized_total_radius": old["factorized_qhx_bound"],
                "sign_factorized_total_radius": candidate["factorized_interval"]["absolute_radius"],
                "sign_direct_qhx_lower": candidate["direct_qhx_interval"]["lower"],
                "sign_direct_qhx_upper": candidate["direct_qhx_interval"]["upper"],
                "sign_direct_qhx_radius": candidate["direct_qhx_interval"]["absolute_radius"],
                "status": "VALID_CONDITIONAL_ALGEBRA_SCENARIO",
            })
    return rows


def _contract_case(contract: dict[str, Any]) -> dict[str, Any]:
    selected = contract["selected_protocol"]["ground_state_discrete_static_force"]
    budget = selected["relative_error_budget"]
    raw_caps = {
        "q": [float(budget["excited_state_q_max_fraction"])] * 4,
        "h": [float(budget["thermal_h_max_fraction"])] * 4,
        "x": [float(budget["mixed_x_max_fraction"])] * 4,
    }
    args = {
        "model_truncation_bound": float(budget["spectral_model_truncation_max_fraction"]),
        "statistical_halfwidth": float(budget["statistical_halfwidth_max_fraction"]),
        "component_fractions": COMPONENT_FRACTIONS,
        "model_fraction": float(budget["spectral_model_truncation_max_fraction"]),
        "statistical_fraction": float(budget["statistical_halfwidth_max_fraction"]),
        "total_fraction": float(budget["linear_total_max_fraction"]),
    }
    old = propagate_absolute_force_budget(raw_caps, 1.0, **args)
    candidate = propagate_sign_aware_absolute_force_budget(raw_caps, 1.0, **args)
    caps = {
        name: {
            "legacy_four_corner_cap": uniform_absolute_loop_cap(
                COMPONENT_FRACTIONS[name], 1.0
            ),
            "sign_aware_balanced_cap": uniform_sign_aware_loop_cap(
                COMPONENT_FRACTIONS[name], 1.0
            ),
        }
        for name in COMPONENTS
    }
    return {"raw_caps": raw_caps, "legacy": old, "candidate": candidate,
            "equal_corner_caps": caps, "budget": budget}


def _plot(case: dict[str, Any], path: Path) -> None:
    old, candidate, budget = case["legacy"], case["candidate"], case["budget"]
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), constrained_layout=True)
    sign_colors = {1: "#2e86ab", -1: "#e07a5f"}

    ax = axes[0]
    for index, (label, sign) in enumerate(zip(CORNER_ORDER, CORNER_SIGNS)):
        ax.bar(index, 1.0, color=sign_colors[sign], width=0.72)
        ax.text(index, 0.52, "+" if sign > 0 else "−", ha="center", va="center",
                fontsize=21, color="white", weight="bold")
        ax.text(index, -0.16, label, ha="center", va="top", fontsize=10)
    ax.set_ylim(-0.38, 1.2)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title("F stencil signs")
    for spine in ax.spines.values():
        spine.set_visible(False)

    ax = axes[1]
    x = np.arange(3)
    width = 0.34
    legacy_values = [old["component_relative_bounds"][name] for name in COMPONENTS]
    signed_values = [candidate["component_relative_absolute_radii"][name]
                     for name in COMPONENTS]
    budgets = [COMPONENT_FRACTIONS[name] for name in COMPONENTS]
    ax.bar(x - width / 2, legacy_values, width, label="four-corner triangle", color="#a8a8a8")
    ax.bar(x + width / 2, signed_values, width, label="signed envelope", color="#2e86ab")
    for i, value in enumerate(budgets):
        ax.hlines(value, i - 0.42, i + 0.42, colors="#b23a48", linewidth=2)
    ax.set_xticks(x, COMPONENTS)
    ax.set_ylabel("force fraction at assumed f_L = 1")
    ax.set_title("Per-component bounds")
    ax.legend(fontsize=8, frameon=False)
    ax.grid(axis="y", alpha=0.2)

    ax = axes[2]
    direct = candidate["direct_qhx_interval"]
    legacy_radius = old["factorized_qhx_bound"]
    allowance = (float(budget["spectral_model_truncation_max_fraction"])
                 + float(budget["statistical_halfwidth_max_fraction"]))
    items = [
        ("legacy q/h/x", -legacy_radius, legacy_radius, "#a8a8a8"),
        ("signed q/h/x", direct["lower"], direct["upper"], "#2e86ab"),
        ("signed + model/stat", direct["lower"] - allowance,
         direct["upper"] + allowance, "#e07a5f"),
    ]
    for y, (label, lower, upper, color) in enumerate(items):
        ax.hlines(y, lower, upper, linewidth=8, color=color)
        ax.plot([lower, upper], [y, y], "|", color="black", markersize=12)
    total_limit = float(budget["linear_total_max_fraction"])
    ax.axvline(total_limit, color="#b23a48", linestyle="--", label="10% total limit")
    ax.axvline(-total_limit, color="#b23a48", linestyle="--")
    ax.set_yticks(range(len(items)), [item[0] for item in items])
    ax.set_xlabel("relative force envelope")
    ax.set_title("Combined bound (conditional)")
    ax.grid(axis="x", alpha=0.2)
    ax.legend(fontsize=8, frameon=False)
    fig.suptitle("Sign-aware F-lane envelope: algebra only, no production inputs")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite existing report: {out}")
    out.mkdir(parents=True)
    snapshots = out / "source_snapshot"
    snapshots.mkdir()
    source_hashes: dict[str, str] = {}
    for key, source in SOURCE_PATHS.items():
        data = source.read_bytes()
        snapshot_name = f"{key}_{source.name}"
        (snapshots / snapshot_name).write_bytes(data)
        source_hashes[key] = sha256(data).hexdigest()

    contract_path = TASK_DIR / "lane_contract_v2.json"
    contract = json.loads(contract_path.read_text(encoding="utf-8"))
    force_contract = contract["selected_protocol"]["ground_state_discrete_static_force"]
    budget = force_contract["relative_error_budget"]
    component_fractions = {
        "q": float(budget["excited_state_q_max_fraction"]),
        "h": float(budget["thermal_h_max_fraction"]),
        "x": float(budget["mixed_x_max_fraction"]),
    }
    rows = _make_rows(component_fractions)
    case = _contract_case(contract)
    old, candidate = case["legacy"], case["candidate"]
    _write_csv(out / "sensitivity.csv", rows)
    _plot(case, out / "sign_aware_envelope.png")

    protocol = {
        "schema": "wilson-f-lane-sign-aware-log-envelope-screen-v1",
        "purpose": "compare the legacy four-corner triangle bound with a conditional sign-aware rectangle",
        "estimand": force_contract["estimand"],
        "corner_order": list(CORNER_ORDER),
        "corner_signs": list(CORNER_SIGNS),
        "grid": {
            "pattern_count": len(CORNER_PATTERNS),
            "scale_count": len(SCALE_GRID),
            "planned": len(rows),
            "valid": len(rows),
            "failed": 0,
            "abstained": 0,
            "patterns": {name: list(values) for name, values in CORNER_PATTERNS.items()},
            "scales_of_contract_caps": list(SCALE_GRID),
        },
        "contract_cap_case": {
            "assumed_positive_force_lower": 1.0,
            "raw_component_caps": case["raw_caps"],
            "legacy_component_relative_bounds": old["component_relative_bounds"],
            "candidate_component_relative_absolute_radii": candidate[
                "component_relative_absolute_radii"
            ],
            "component_limits": candidate["component_limits"],
            "legacy_total_relative_bound": old["total_relative_bound"],
            "candidate_total_relative_bound": candidate["total_relative_bound"],
            "total_limit": candidate["limits"]["total_fraction"],
            "legacy_gate_pass": old["assumption_only_numeric_gate_pass"],
            "candidate_gate_pass": candidate["assumption_only_numeric_gate_pass"],
            "equal_corner_component_caps": case["equal_corner_caps"],
        },
        "production_evidence": {
            "production_inputs_read": False,
            "physical_measurement_denominator": {
                "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
            },
            "physical_score": None,
            "certification_status": (
                "NOT_CERTIFIED_REQUIRES_ESTIMATOR_MATCHED_RECEIPTS_REVIEW_AND_CALIBRATION"
            ),
        },
        "assumptions": candidate["assumptions"],
        "source_hashes": source_hashes,
    }
    (out / "source_hashes.json").write_bytes(_json_bytes(source_hashes))
    (out / "protocol.json").write_bytes(_json_bytes(protocol))

    readme = f"""# Wilson F-lane sign-aware four-corner envelope

**Method-only algebra screen.** No production Wilson data, sealed inputs, GPU or QUDA were read. `physical_score=null`; the absolute stout ground-state force remains uncertified.

## Bound

For ordered corners `{', '.join(CORNER_ORDER)}`, the log-correction stencil uses signs `{CORNER_SIGNS}`. If `d_j=log(1+q_j+h_j+x_j)` and `0<=d_j<=b_j`, the tight rectangular interval is

```text
[-(b36+b25), b35+b26].
```

For equal `b_j=b`, the interval is `[-2b,2b]`; the legacy triangle envelope is `[-4b,4b]`. With unequal bounds the signed interval can be off-centre, so the reducer reports both interval half-width and zero-centred absolute radius. The implementation compares direct `log1p(q+h+x)` with the factorized upper bound `log1p(q)+log1p(h)+log1p(x)`. The existing production reducer is unchanged.

![Sign stencil and conditional bound comparison](sign_aware_envelope.png)

## Current contract caps as an assumed scenario

At assumed positive force lower bound `f_L=1`, raw component caps `q=1.5%`, `h=1.5%`, `x=1.0%` give legacy component fractions `{old['component_relative_bounds']}` and candidate sign-aware component radii `{candidate['component_relative_absolute_radii']}`. After the current model and statistical allowances, the legacy and candidate total relative bounds are `{old['total_relative_bound']:.6f}` and `{candidate['total_relative_bound']:.6f}`, against the existing `{candidate['limits']['total_fraction']:.1%}` limit. Both routes fail the component and total gates under this assumed scenario.

For balanced equal corners, the raw cap satisfying a component budget `epsilon*f_L` changes from `expm1(epsilon*f_L/4)` under the triangle bound to `expm1(epsilon*f_L/2)` under the sign-aware bound. These are planning formulas, not measured q/h/x values. No threshold has changed.

## Denominators and flow

- Algebra scenarios: planned/valid/failed/abstained = `{len(rows)}/{len(rows)}/0/0`.
- Physical evidence gate: planned/valid/failed/abstained = `1/0/0/1`.

```text
four stout corners -> nonnegative log-correction bounds -> apply (-,+,+,-)
  -> signed interval + legacy triangle envelope -> unchanged force gates
  -> force-stencil review + estimator-matched receipts and calibration -> otherwise ABSTAIN
```

Remaining evidence includes an independently reviewed stencil-to-estimator mapping, simultaneous q/h/x corner receipts, a positive force-scale lower bound, omitted-state/model and statistical bounds, and calibration against the primary finite-`N_t` ground-state estimator. The finite-`T` Creutz proxy does not provide those receipts.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {
        path.relative_to(out).as_posix(): _hash(path)
        for path in sorted(out.rglob("*"))
        if path.is_file() and path.name != "artifact_hashes.json"
    }
    (out / "artifact_hashes.json").write_bytes(_json_bytes(artifacts))
    return {
        "output": str(out),
        "planned": len(rows),
        "valid": len(rows),
        "failed": 0,
        "abstained": 0,
        "physical_score": None,
        "legacy_total_relative_bound": old["total_relative_bound"],
        "candidate_total_relative_bound": candidate["total_relative_bound"],
        "candidate_gate_pass": candidate["assumption_only_numeric_gate_pass"],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(build(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
