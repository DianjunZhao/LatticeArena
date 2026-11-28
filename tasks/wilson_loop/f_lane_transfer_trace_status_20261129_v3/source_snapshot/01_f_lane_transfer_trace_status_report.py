"""Build a deterministic report for fitted-transition chart-status receipts."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import shutil
import sys
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

from core.source_integrity import capture_source_snapshot
from tasks.wilson_loop import f_lane_transfer_trace_reader as reader


TASK_DIR = Path(__file__).resolve().parent
OUTPUT_DIR = TASK_DIR / "f_lane_transfer_trace_status_20261129_v3"


def _sha_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _sha_file(path: Path) -> str:
    return _sha_bytes(path.read_bytes())


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError("transition status report requires at least one row")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _fixture() -> tuple[dict[str, Any], dict[str, Any]]:
    """Return one small, explicit fit-summary fixture; no fitting is run."""
    epsilon = [0.0, 0.18, 0.31]
    static_by_radius = {"2": [0.42, 0.71, 1.03], "3": [0.51, 0.83, 1.17]}
    overlaps_by_radius: dict[str, list[Any]] = {}
    for radius in reader.RADIUS_ORDER:
        values = np.empty((len(epsilon), 3, len(reader.KERNEL_ORDER), 2), dtype=float)
        for m in range(len(epsilon)):
            for n in range(3):
                for kernel in range(len(reader.KERNEL_ORDER)):
                    values[m, n, kernel] = (
                        0.20 + 0.03 * m + 0.02 * n + 0.01 * kernel,
                        0.01 * (m - n) * (kernel + 1),
                    )

        # A sub-floor operator-0 anchor is rescued by operator 2.
        if radius == 2:
            values[0, 1, 0] = (np.exp(-13.0), 0.0)
            values[0, 1, 1] = (0.10, 0.0)
            values[0, 1, 2] = (0.20, 0.0)
            # No component reaches the log-amplitude lower bound.
            values[0, 2, :] = (np.exp(-13.2), 0.0)
        # A large non-pivot component exceeds the rectangular-coordinate bound.
        # The global pivot chart can represent it; hybrid deliberately preserves
        # operator 0 because it only falls back for the lower-bound trigger.
        if radius == 3:
            values[1, 1, 0] = (0.25, 0.0)
            values[1, 1, 1] = (6.0, 0.0)
            values[1, 1, 2] = (0.40, 0.0)
        overlaps_by_radius[str(radius)] = values.tolist()

    fit = {
        "schema": reader.FIT_SCHEMA,
        "radius_order": list(reader.RADIUS_ORDER),
        "kernel_order": list(reader.KERNEL_ORDER),
        "vacuum_energies": epsilon,
        "static_energies_by_R": static_by_radius,
        "transition_overlaps_by_R": overlaps_by_radius,
    }
    contract_bytes = reader.CONTRACT_PATH.read_bytes()
    fit_bytes = (json.dumps(fit, sort_keys=True, separators=(",", ":")) + "\n").encode()
    manifest = {
        "schema": reader.MANIFEST_SCHEMA,
        "split_id": "F_open_synthetic_chart_status_fixture",
        "chain_id": "deterministic-software-fixture-no-chain",
        "geometry": "S16T16",
        "action": "wilson_gauge_beta6",
        "radius_order": list(reader.RADIUS_ORDER),
        "kernel_order": list(reader.KERNEL_ORDER),
        "time_extents": list(reader.TIME_EXTENTS),
        "temporal_extents": list(reader.TEMPORAL_EXTENTS),
        "fit_summary_sha256": _sha_bytes(fit_bytes),
        "source_protocol_sha256": _sha_bytes(contract_bytes),
    }
    return {"fit": fit, "fit_bytes": fit_bytes, "contract_bytes": contract_bytes}, manifest


def _status_figure(path: Path, rows: list[dict[str, Any]]) -> None:
    rows = sorted(rows, key=lambda row: (row["R"], row["vacuum_state"], row["static_state"]))
    columns = ["fixed_chart_status", "pivot_chart_status", "hybrid_chart_status"]
    labels = ["Fixed operator 0", "Global largest pivot", "Hybrid lower-bound fallback"]
    color_codes = {
        "IN_BOUNDS": 0, "OP0_IN_BOUNDS": 0, "ALTERNATE_PIVOT_IN_BOUNDS": 1,
        "OUT_OF_BOUNDS": 2, "NOT_EVALUABLE": 3,
    }
    matrix = np.asarray([[color_codes[row[column]] for column in columns] for row in rows])
    from matplotlib.colors import ListedColormap

    colors = ["#5b9d72", "#4e79a7", "#c95c54", "#9a9a9a"]
    fig, axis = plt.subplots(figsize=(8.3, 7.2))
    axis.imshow(matrix, aspect="auto", interpolation="nearest", cmap=ListedColormap(colors),
                vmin=-0.5, vmax=3.5)
    axis.set_xticks(range(len(labels)), labels, rotation=12, ha="right")
    axis.set_yticks(range(len(rows)),
                    [f"R{row['R']} · m{row['vacuum_state']} · n{row['static_state']}"
                     for row in rows], fontsize=8)
    axis.set_xlabel("Coordinate-chart feasibility at the supplied fitted point")
    axis.set_title("Transition-level Wilson F chart status (deterministic CPU fixture)")
    axis.set_xticks(np.arange(-0.5, len(labels), 1), minor=True)
    axis.set_yticks(np.arange(-0.5, len(rows), 1), minor=True)
    axis.grid(which="minor", color="white", linewidth=1.2)
    axis.tick_params(which="minor", bottom=False, left=False)
    axis.legend(handles=[
        Patch(color=colors[0], label="IN_BOUNDS / OP0_IN_BOUNDS"),
        Patch(color=colors[1], label="ALTERNATE_PIVOT_IN_BOUNDS"),
        Patch(color=colors[2], label="OUT_OF_BOUNDS"),
        Patch(color=colors[3], label="NOT_EVALUABLE"),
    ], loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def build(output_dir: Path = OUTPUT_DIR) -> dict[str, Any]:
    output_dir.mkdir(parents=True, exist_ok=False)
    source_dir = output_dir / "source_fixture"
    source_dir.mkdir()
    fixture, manifest = _fixture()
    contract_bytes = fixture["contract_bytes"]
    fit_bytes = fixture["fit_bytes"]
    manifest_bytes = (json.dumps(manifest, sort_keys=True, separators=(",", ":")) + "\n").encode()
    source_payloads = {
        "manifest.json": manifest_bytes,
        "fit_summary.json": fit_bytes,
        "lane_contract.json": contract_bytes,
    }
    for name, payload in source_payloads.items():
        (source_dir / name).write_bytes(payload)
    names = {"transfer_manifest": "manifest.json", "transfer_fit": "fit_summary.json",
             "lane_contract": "lane_contract.json"}
    snapshot = capture_source_snapshot(
        source_dir, {alias: _sha_bytes(source_payloads[path]) for alias, path in names.items()}, names,
    )
    result = reader.read_transfer_trace_snapshot(snapshot)
    rows = result["transition_chart_status"]
    _write_csv(output_dir / "transition_chart_status.csv", [{
        key: (json.dumps(value, sort_keys=True) if isinstance(value, list) else value)
        for key, value in row.items()
    } for row in rows])
    _status_figure(output_dir / "transition_chart_status.png", rows)
    _write_json(output_dir / "protocol.json", {
        "schema": "wilson-f-transition-chart-status-report-v1",
        "reader_result_schema": result["schema"],
        "input": "one explicit deterministic fit-summary fixture; no raw correlators, fitting, or production data",
        "unit": "one (R,m,n) transition overlap vector across the ordered bare-operator basis",
        "charts": ["fixed operator-0", "global largest-component pivot", "hybrid op0-then-largest fallback"],
        "coordinate_bounds": result["transition_chart_contract"]["bounds"],
        "status_semantics": result["transition_chart_contract"]["scope"],
        "physical_score": None,
        "certified": False,
    })
    summary = {
        "schema": "wilson-f-transition-chart-status-report-summary-v1",
        "classification": "deterministic software-interface fixture; not a production fit or physical result",
        "q_h_x_cell_denominator": result["cell_denominator"],
        "transition_chart_contract": result["transition_chart_contract"],
        "physical_measurement_denominator": result["physical_measurement_denominator"],
        "certification_gate_denominator": result["certification_gate_denominator"],
        "physical_score": None,
        "certified": False,
    }
    _write_json(output_dir / "summary.json", summary)
    rows_md = [
        "# Wilson F transition chart-status handoff",
        "",
        "**Classification:** deterministic CPU software fixture only. It checks status propagation from an open fit-summary-shaped input; it does not generate Wilson data, run a fit, or establish a physical overlap bound.",
        "",
        "![Transition-level chart status](transition_chart_status.png)",
        "",
        "## Flow",
        "",
        "`immutable fixture bytes -> strict manifest / fit / contract validation -> enumerate each (R,m,n) overlap vector -> encode fixed, global-pivot and hybrid coordinates -> preserve IN_BOUNDS / OUT_OF_BOUNDS / NOT_EVALUABLE -> independently compute 24 q/h/x cells`.",
        "",
        "Each transition table row is one complete three-operator overlap vector. Bounds are the existing paired CPU chart bounds: log pivot amplitude in `[-12,4]`, and each non-pivot real/imaginary coordinate in `[-5,5]`. These bounds describe optimizer coordinates only; they are not a physical overlap floor or a contamination bound.",
        "",
        "| Chart | In bounds | Out of bounds | Not evaluable |",
        "|---|---:|---:|---:|",
    ]
    counts = result["transition_chart_contract"]
    fixed = counts["fixed_status_counts"]
    pivot_counts = counts["pivot_status_counts"]
    hybrid = counts["hybrid_status_counts"]
    rows_md += [
        f"| Fixed operator 0 | {fixed['IN_BOUNDS']} | {fixed['OUT_OF_BOUNDS']} | {fixed['NOT_EVALUABLE']} |",
        f"| Global largest pivot | {pivot_counts['IN_BOUNDS']} | {pivot_counts['OUT_OF_BOUNDS']} | {pivot_counts['NOT_EVALUABLE']} |",
        f"| Hybrid fallback | {hybrid['OP0_IN_BOUNDS'] + hybrid['ALTERNATE_PIVOT_IN_BOUNDS']} | {hybrid['OUT_OF_BOUNDS']} | {hybrid['NOT_EVALUABLE']} |",
        "",
        "In this deliberately small fixture, one fixed-chart failure is rescued by the largest-pivot chart and hybrid fallback; a second transition has all components below the log-amplitude bound; a third has a large non-pivot component that the global pivot chart can encode while hybrid retains operator 0 and remains out of bounds. This demonstrates distinct statuses and a limitation of the current hybrid trigger; it is not a comparative performance claim.",
        "",
        f"The q/h/x reader still evaluates **{result['cell_denominator']['valid']}/{result['cell_denominator']['planned']}** cells. Authorized production measurements are **{result['physical_measurement_denominator']['planned']}**; the F certification gate remains **{result['certification_gate_denominator']['valid']}/{result['certification_gate_denominator']['planned']}**. All 18 transition rows are in `transition_chart_status.csv`; captured fixture inputs and SHA-256 receipts are retained alongside this report.",
        "",
        "No production or sealed Wilson bytes, GPU, or QUDA were accessed. The transition statuses do not prove exporter conventions, optimizer convergence, statistical coverage, overlap calibration, matched-`Nt=32` thermal/mixed contamination bounds, force units, independent review, or authorization. Wilson C finite-`T` Creutz and F ground-state static force remain separate and `NOT_READY/UNCERTIFIED`; F remains `GROUND_STATE_FORCE_UNCERTIFIED` and `physical_score=null`.",
        "",
    ]
    (output_dir / "README.md").write_text("\n".join(rows_md), encoding="utf-8")

    source_map = {
        "tasks/wilson_loop/f_lane_transfer_trace_reader.py": Path(reader.__file__),
        "tasks/wilson_loop/f_lane_transfer_trace_status_report.py": Path(__file__),
        "tasks/wilson_loop/lane_contract_v2.json": reader.CONTRACT_PATH,
        "core/source_integrity.py": REPO_ROOT / "core/source_integrity.py",
        "tests/test_wilson_f_lane_transfer_trace_reader.py": REPO_ROOT / "tests/test_wilson_f_lane_transfer_trace_reader.py",
    }
    source_hashes = {name: _sha_file(path) for name, path in source_map.items()}
    source_snapshot_dir = output_dir / "source_snapshot"
    source_snapshot_dir.mkdir()
    for index, (name, path) in enumerate(source_map.items()):
        shutil.copyfile(path, source_snapshot_dir / f"{index:02d}_{Path(name).name}")
    _write_json(output_dir / "source_hashes.json", {
        "denominator": {"unit": "source_file", "planned": len(source_hashes),
                        "valid": len(source_hashes), "failed": 0, "abstained": 0},
        "sources": {name: {"sha256": digest,
                           "snapshot": f"source_snapshot/{index:02d}_{Path(name).name}"}
                    for index, (name, digest) in enumerate(source_hashes.items())},
    })
    artifacts = [
        "README.md", "protocol.json", "summary.json", "transition_chart_status.csv",
        "transition_chart_status.png", "source_hashes.json",
        *[f"source_fixture/{name}" for name in source_payloads],
        *[f"source_snapshot/{index:02d}_{Path(name).name}"
          for index, name in enumerate(source_map)],
    ]
    _write_json(output_dir / "artifact_hashes.json", {
        name: _sha_file(output_dir / name) for name in artifacts
    })
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
