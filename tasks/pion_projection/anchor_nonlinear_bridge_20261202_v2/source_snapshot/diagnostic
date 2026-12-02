"""Generate a synthetic, auditable diagnostic for the Pion anchor bridge.

The report demonstrates denominator reweighting and the Jensen remainder on
small positive two-state fixtures. It is not a chain-coverage calibration or
a physical anchor result.
"""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TASK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TASK_DIR.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from tasks.pion_projection.anchor_nonlinear_bridge import (
    R_SUPPORT,
    propagate_anchor_bridge_from_mean_box,
)


DEFAULT_OUT = TASK_DIR / "anchor_nonlinear_bridge_20261202_v2"
R_SCALE = 2.9
TOY_R_SUPPORT = (1.2, 2.0)
SPECTRAL_BIAS_ASSUMPTION = (0.0, 0.01)
TARGET_ALIGNMENT_ASSUMPTION = 0.005
SOURCE_PATHS = {
    "diagnostic": Path(__file__),
    "bridge_reducer": TASK_DIR / "anchor_nonlinear_bridge.py",
    "anchor_scalar_reader": TASK_DIR / "anchor_scalar_reader.py",
    "anchor_vector_box": TASK_DIR / "bounded_block_risk_anchor_vector.py",
    "risk_contract": TASK_DIR / "bounded_block_risk_contract_v1.json",
}


def _sha(payload: bytes) -> str:
    return sha256(payload).hexdigest()


def _json_bytes(value: dict[str, Any]) -> bytes:
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def _point_box(a: float, b: float, c: float, d: float) -> dict[str, tuple[float, float]]:
    return {
        "u_C4": (a, a),
        "v_half_C3_plus_C5": (b, b),
        "r_v_over_u": (c, c),
        "r_squared": (d, d),
    }


def _scenarios() -> list[dict[str, Any]]:
    r = np.asarray([1.2, 2.0], dtype=float)
    specifications = [
        ("equal_denominator", np.asarray([1.0, 1.0])),
        ("low_r_heavy", np.asarray([3.0, 1.0])),
        ("high_r_heavy", np.asarray([1.0, 3.0])),
    ]
    rows = []
    for name, u in specifications:
        v = u * r
        a, b = float(u.mean()), float(v.mean())
        c, d = float(r.mean()), float(np.square(r).mean())
        bridge = propagate_anchor_bridge_from_mean_box(
            _point_box(a, b, c, d),
            r_support_interval=TOY_R_SUPPORT,
            spectral_bias_interval=SPECTRAL_BIAS_ASSUMPTION,
            target_alignment_abs_bound=TARGET_ALIGNMENT_ASSUMPTION,
            score_scale_R=R_SCALE,
        )
        exact = float(np.arccosh(r).mean() - np.arccosh(b / a))
        nonlinear_lower, nonlinear_upper = bridge["nonlinear_map_difference_interval"]
        if not nonlinear_lower <= exact <= nonlinear_upper:
            raise ArithmeticError(f"scenario {name} violates the derived remainder interval")
        rows.append({
            "scenario_id": name,
            "assumed_toy_r_support_lower": TOY_R_SUPPORT[0],
            "assumed_toy_r_support_upper": TOY_R_SUPPORT[1],
            "u_state_1": float(u[0]), "u_state_2": float(u[1]),
            "r_state_1": float(r[0]), "r_state_2": float(r[1]),
            "mean_u_a": a, "mean_v_b": b, "mean_r_c": c,
            "mean_r2_d": d, "weighted_ratio_s": b / a,
            "mean_statewise_acosh_r": float(np.arccosh(r).mean()),
            "aggregate_acosh_s": float(np.arccosh(b / a)),
            "exact_nonlinear_difference": exact,
            "weight_shift_h_lower": bridge["weight_shift_h_interval"][0],
            "weight_shift_h_upper": bridge["weight_shift_h_interval"][1],
            "jensen_remainder_lower": bridge["jensen_remainder_interval"][0],
            "nonlinear_difference_lower": nonlinear_lower,
            "nonlinear_difference_upper": nonlinear_upper,
            "assumed_spectral_bias_lower": SPECTRAL_BIAS_ASSUMPTION[0],
            "assumed_spectral_bias_upper": SPECTRAL_BIAS_ASSUMPTION[1],
            "assumed_target_alignment_abs": TARGET_ALIGNMENT_ASSUMPTION,
            "anchor_to_target_bias_lower": bridge["anchor_to_target_bias_interval"][0],
            "anchor_to_target_bias_upper": bridge["anchor_to_target_bias_interval"][1],
            "common_bias_upper_C": bridge["common_bias_upper_C"],
            "common_bias_over_R": bridge["common_bias_over_R"],
            "illustrative_total_center": exact + 0.5 * sum(SPECTRAL_BIAS_ASSUMPTION),
            "denominator_planned": 2, "denominator_valid": 2,
            "denominator_failed": 0, "denominator_abstained": 0,
        })
    if not (rows[1]["weight_shift_h_lower"] > 0
            and rows[2]["weight_shift_h_upper"] < 0
            and abs(rows[0]["weight_shift_h_lower"]) < 1e-12):
        raise ArithmeticError("denominator-swap controls did not produce the expected weight-shift signs")
    return rows


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _plot(path: Path, rows: list[dict[str, Any]]) -> None:
    labels = [row["scenario_id"].replace("_", " ") for row in rows]
    y = np.arange(len(rows))
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8), layout="constrained")
    for index, row in enumerate(rows):
        axes[0].plot(
            [row["nonlinear_difference_lower"], row["nonlinear_difference_upper"]],
            [index, index], color="#2378a5", linewidth=5, solid_capstyle="round",
        )
        axes[0].plot(row["exact_nonlinear_difference"], index, "o", color="#bf4b35",
                     markersize=7, label="exact toy value" if index == 0 else None)
        axes[0].plot(0.5 * (row["weight_shift_h_lower"] + row["weight_shift_h_upper"]),
                     index + 0.16, marker="D", linestyle="none", color="#508d52",
                     markersize=5, label="denominator-weight term h" if index == 0 else None)
    axes[0].axvline(0.0, color="black", linewidth=0.8)
    axes[0].set(yticks=y, yticklabels=labels, xlabel="mass-unit difference",
                title="Weighted-map term and Jensen enclosure")
    axes[0].grid(axis="x", alpha=0.2)
    axes[0].legend(fontsize=8)

    for index, row in enumerate(rows):
        axes[1].plot([row["anchor_to_target_bias_lower"], row["anchor_to_target_bias_upper"]],
                     [index, index], color="#654b96", linewidth=5, solid_capstyle="round")
        axes[1].plot(row["illustrative_total_center"], index, "o", color="#bf4b35",
                     markersize=6)
    threshold = 0.01 * R_SCALE
    axes[1].axvline(-threshold, color="#d17a22", linestyle="--", label=r"$C=0.01R$")
    axes[1].axvline(threshold, color="#d17a22", linestyle="--")
    axes[1].axvline(0.0, color="black", linewidth=0.8)
    axes[1].set(yticks=y, yticklabels=labels, xlabel=r"assumed anchor-to-target bias interval ($a_t m_\pi$)",
                title="Total interval with assumed spectral/map bounds")
    axes[1].grid(axis="x", alpha=0.2)
    axes[1].legend(fontsize=8)
    fig.suptitle("Synthetic two-state bridge diagnostic — not production coverage")
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)


def _hash_artifacts(output: Path) -> dict[str, str]:
    files = sorted(path for path in output.rglob("*")
                   if path.is_file() and path.name != "artifact_hashes.json")
    hashes = {str(path.relative_to(output)): _sha(path.read_bytes()) for path in files}
    (output / "artifact_hashes.json").write_bytes(_json_bytes({
        "schema": "pion-anchor-nonlinear-bridge-artifact-hashes-v1",
        "artifacts": hashes,
    }))
    return hashes


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite existing output: {out}")
    source_bytes = {name: path.read_bytes() for name, path in SOURCE_PATHS.items()}
    source_hashes = {name: _sha(payload) for name, payload in source_bytes.items()}
    rows = _scenarios()
    out.mkdir(parents=True)
    _write_csv(out / "component_decomposition.csv", rows)
    summary = {
        "schema": "pion-anchor-nonlinear-bridge-summary-v1",
        "classification": "SYNTHETIC_TWO_STATE_FORMULA_DIAGNOSTIC_NOT_COVERAGE",
        "feature_order": ["u=C_fold(4)", "v=(C_fold(3)+C_fold(5))/2", "r=v/u", "r^2"],
        "frozen_scalar_map_r_support": list(R_SUPPORT),
        "assumed_toy_r_support": list(TOY_R_SUPPORT),
        "assumed_spectral_bias_interval": list(SPECTRAL_BIAS_ASSUMPTION),
        "assumed_target_alignment_abs_bound": TARGET_ALIGNMENT_ASSUMPTION,
        "score_scale_R": R_SCALE,
        "required_C_over_R": 0.01,
        "bridge_arithmetic": (
            "100-digit Decimal floor/ceiling operations; correctly-rounded square roots expanded to adjacent Decimal values; final float conversion directed outward"
        ),
        "scenarios": rows,
        "denominator": {"unit": "synthetic anchor state", "planned": 6,
                        "valid": 6, "failed": 0, "abstained": 0},
        "physical_anchor_input": {"planned": 0, "valid": 0, "failed": 0, "abstained": 0},
        "reference_gate": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "assumptions": [
            "the toy has two equally weighted states per scenario",
            "u values are positive and r values lie within the frozen t=4 map support",
            "spectral-bias and target-alignment bounds are illustrative inputs, not measured receipts",
            "there is no Markov chain, sampling uncertainty, production source or sealed data",
        ],
        "physical_score": None,
        "source_hashes": source_hashes,
    }
    (out / "summary.json").write_bytes(_json_bytes(summary))
    protocol = {
        "schema": "pion-anchor-nonlinear-bridge-protocol-v1",
        "classification": summary["classification"],
        "source_hashes": source_hashes,
        "feature_order": summary["feature_order"],
        "r_support": list(TOY_R_SUPPORT),
        "scalar_map_full_r_support": list(R_SUPPORT),
        "spectral_bias_interval_assumption": list(SPECTRAL_BIAS_ASSUMPTION),
        "target_alignment_abs_assumption": TARGET_ALIGNMENT_ASSUMPTION,
        "diagnostic_checks": [
            "exact statewise acosh mean difference lies in h-J to h",
            "equal denominator produces zero weight-shift term",
            "swapping positive denominator weights reverses the sign of h",
            "all planned synthetic states are retained in each scenario denominator",
            "bridge interval arithmetic uses Decimal floor/ceiling and outward square-root enclosures",
        ],
        "status": "synthetic-only; no confidence coverage or physical bridge established",
        "physical_score": None,
    }
    (out / "protocol.json").write_bytes(_json_bytes(protocol))
    source_dir = out / "source_snapshot"
    source_dir.mkdir()
    for name, payload in source_bytes.items():
        (source_dir / name.replace("/", "_")).write_bytes(payload)
    (out / "source_hashes.json").write_bytes(_json_bytes({
        "schema": "pion-anchor-nonlinear-bridge-source-hashes-v1",
        "sources": source_hashes,
    }))
    _plot(out / "bias_decomposition.png", rows)
    readme = [
        "# Pion anchor nonlinear bridge: synthetic formula diagnostic",
        "",
        "**Classification:** two-state synthetic formula check only. No Pion configuration, anchor/reference bytes, sealed split, GPU or QUDA input was read. `physical_score=null`.",
        "",
        "## Frozen map and decomposition",
        "",
        "For each same-state folded PP row, define `u=C_fold(4)`, `v=(C_fold(3)+C_fold(5))/2`, and `r=v/u`. The ensemble-map ratio is `s=E[v]/E[u]`, while the scalar-map mean uses `E[acosh(r)]`. Positive `u` makes `s` a `u`-weighted mean of `r`.",
        "",
        r"With `g(r)=acosh(r)`, the local decomposition is `E[g(r)]-g(s)=h+remainder`, where `h=g'(s)(E[r]-s)` and the negative remainder is enclosed by `-J <= remainder <= 0`. This toy uses its declared `r` support `[1.2,2.0]` to bound curvature; the production default remains the much wider map support `[cosh(0.1),cosh(3)]`. A narrower interval is usable only if an external receipt covers all planned states; sample extrema do not establish it. Adding an assumed spectral interval `[0,S]` and symmetric target-alignment bound `[-D,D]` gives the displayed total interval.",
        "",
        "![Denominator weighting, Jensen enclosure, and total conditional bias intervals](bias_decomposition.png)",
        "",
        "## Numerical cases and denominator",
        "",
        "The same two `r` values (1.2 and 2.0) are paired with equal, low-r-heavy and high-r-heavy positive denominators. The equal case has `h=0`; swapping denominator weights reverses the sign of `h`. In the left panel, the red marker is the exact nonlinear difference, the blue interval is the reducer's enclosure, and the green diamond marks `h`. In the right panel, the red marker is the total-bias center under `S=0.005,D=0`; the purple interval uses explicitly assumed `S=[0,0.01]` and `D=0.005` only to illustrate the `C/R=0.01` gate.",
        "",
        "Each of the three toy scenarios has planned/valid/failed/abstained=`2/2/0/0`; total synthetic denominator=`6/6/0/0`. Physical anchor/reference denominator=`0/0/0/0`; the reference gate remains `1/0/0/1`.",
        "",
        "## Data flow and limitations",
        "",
        "```text",
        "same captured PP state rows -> u,v -> r=v/u and r^2 -> simultaneous four-mean box",
        " -> weighted-ratio interval s -> h and Jensen remainder interval [-J,0]",
        " -> add separately covered spectral and target-alignment bounds -> C_U/R check",
        " -> retain planned/failed denominators; any unsupported row or receipt abstains",
        "```",
        "",
        "The synthetic cases check the algebra and weight-sign behavior. The bridge now propagates each supplied binary64 mean-box endpoint through 100-digit Decimal floor/ceiling operations, encloses square roots by adjacent Decimal values, and rounds the final binary64 endpoints outward. This does not verify that the upstream Markov mean box itself is a fully outward arithmetic certificate. It also does not verify finite support for `u,v`, a Markov pseudo-gap, burn-in/TV, joint coverage, positive-spectrum identification, spectral bias `S`, target alignment `D`, or independence from the score chain. The real snapshot wrapper therefore records support/chain authentication as false and cannot emit a certified score.",
        "",
        "Current state remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs closed. Production closure still needs a permitted same-source anchor snapshot, independently justified `u,v` support or tail receipt, chain receipts, joint four-moment coverage, positive-spectrum/overlap evidence, and an independent E-reference/target-alignment bridge.",
        "",
        "## Reproduction",
        "",
        "```bash",
        "python tasks/pion_projection/anchor_nonlinear_bridge_diagnostic.py",
        "python -m pytest -q tests/test_pion_anchor_nonlinear_bridge.py --tb=short",
        "```",
    ]
    (out / "README.md").write_text("\n".join(readme) + "\n", encoding="utf-8")
    hashes = _hash_artifacts(out)
    return {"summary": summary, "artifact_hashes": hashes}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    result = build(args.output)
    print(json.dumps({
        "status": result["summary"]["classification"],
        "output": str(args.output),
        "scenario_count": len(result["summary"]["scenarios"]),
        "artifact_count": len(result["artifact_hashes"]),
        "physical_score": None,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
