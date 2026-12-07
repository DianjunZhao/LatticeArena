"""Run the retained Wilson C/F snapshot readers on synthetic fixtures.

This is a reproducible CPU interface diagnostic, not production evidence.
The script refuses to replace an existing output directory.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tasks.wilson_loop.lane_contract import selected_protocol
from tasks.wilson_loop.force_summary_reader import read_force_summary_snapshots

TASK_DIR = Path(__file__).resolve().parent
HELPER_PATH = REPO_ROOT / "tests/test_wilson_evidence_adapter.py"
SOURCE_PATHS = (
    "tasks/wilson_loop/c_lane_snapshot_reader.py",
    "tasks/wilson_loop/force_summary_reader.py",
    "tasks/wilson_loop/spectral_q_bound_reader.py",
    "tasks/wilson_loop/evidence_adapter.py",
    "tasks/wilson_loop/lane_contract.py",
    "tasks/wilson_loop/lane_contract_v2.json",
    "tests/test_wilson_evidence_adapter.py",
    "tasks/wilson_loop/synthetic_lanes_e2e_20261207_v1/run_pipeline.py",
)


def _load_helpers():
    spec = importlib.util.spec_from_file_location("wilson_evidence_fixture_helpers", HELPER_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot import the retained Wilson synthetic fixture helpers")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _clean(value: Any) -> Any:
    if hasattr(value, "item") and callable(value.item):
        try:
            value = value.item()
        except (ValueError, TypeError):
            pass
    if isinstance(value, dict):
        return {str(key): _clean(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_clean(item) for item in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    return repr(value)


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(_clean(value), indent=2, sort_keys=True,
                               allow_nan=False) + "\n", encoding="utf-8")


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _denominator(value: Any, fallback_unit: str) -> dict[str, Any]:
    if isinstance(value, dict) and all(key in value for key in
                                      ("planned", "valid", "failed", "abstained")):
        return {"unit": value.get("unit", fallback_unit),
                **{key: value[key] for key in ("planned", "valid", "failed", "abstained")}}
    return {"unit": fallback_unit, "planned": 0, "valid": 0, "failed": 0,
            "abstained": 0}


def _figure(path: Path, c_den: dict[str, Any], f_den: dict[str, Any],
            f_matrix: dict[str, Any], f_cells: dict[str, Any],
            failure_den: dict[str, Any], gate_status: str) -> None:
    labels = ["C immutable\nsource files", "C planned\nconfigurations",
              "F summary\nroutes", "F estimator\nbridge files",
              "F Nt=16\nconfigurations", "F Nt=32\nconfigurations",
              "F spectral q\ncells", "F force q-corner\nreconciliation",
              "F missing-route\nnegative control"]
    entries = [c_den, c_den.get("configuration_denominator", {}),
               f_den.get("force_summary_routes", {}),
               f_den.get("estimator_bridge_source_denominator", {}),
               f_matrix.get("nt16", {}), f_matrix.get("nt32", {}),
               f_cells.get("q", {}), f_cells.get("qhx", {}), failure_den]
    numerators = [int(item.get("valid", 0)) for item in entries]
    totals = [int(item.get("planned", 0)) for item in entries]
    colors = ["#59a14f" if n == d and d else "#e15759"
              for n, d in zip(numerators, totals)]
    fig, axis = plt.subplots(figsize=(12.2, 4.5))
    bars = axis.bar(range(len(labels)), numerators, color=colors, width=0.68)
    axis.set_xticks(range(len(labels)), labels, fontsize=9)
    axis.set_ylabel("valid entries")
    axis.set_ylim(0, max(1, max(totals, default=1)) * 1.22)
    axis.grid(axis="y", alpha=0.2)
    for bar, numerator, denominator in zip(bars, numerators, totals):
        axis.text(bar.get_x() + bar.get_width() / 2,
                  bar.get_height() + max(0.05, max(totals, default=1) * 0.025),
                  f"{numerator}/{denominator}", ha="center", va="bottom", fontsize=9)
    axis.set_title("Wilson C finite-T Creutz and F ground-state force: synthetic reader flow")
    fig.text(0.5, 0.015,
             f"C and F are separate estimands · synthetic fixture only · final F gate: {gate_status} · physical_score=null",
             ha="center", fontsize=9, color="#444444")
    fig.tight_layout(rect=(0, 0.07, 1, 0.95))
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def build(output_dir: Path = TASK_DIR) -> dict[str, Any]:
    existing = ([path for path in output_dir.iterdir() if path != Path(__file__).resolve()]
                if output_dir.exists() else [])
    if existing:
        raise FileExistsError(f"refusing to overwrite non-empty diagnostic directory: {output_dir}")
    output_dir.mkdir(parents=True, exist_ok=True)
    helper = _load_helpers()

    c_input = output_dir / "c_calibration_fixture"
    c_input.mkdir()
    c_envelope, c_receipt, c_routes, c_snapshot, _measurement = (
        helper._creutz_snapshot_fixture(c_input)
    )
    c_result = helper.apply_wilson_creutz_snapshot_gate(
        helper._ready_state("operator", "numerical"), c_envelope, c_receipt,
        required_source_hashes=c_routes, source_snapshot=c_snapshot,
    )
    c_reader = c_result.get("creutz_snapshot_reader", {})

    f_input = output_dir / "f_matched_matrix_fixture"
    f_input.mkdir()
    f_envelopes, f_receipt, f_routes, f_snapshots, _summary_bytes = (
        helper._force_summary_snapshot_bundle(f_input)
    )
    f_result = helper.apply_wilson_force_snapshot_gate(
        helper._ready_state("operator", "reference", "numerical"),
        f_envelopes, f_receipt,
        required_source_hashes_by_envelope=f_routes,
        source_snapshots_by_envelope=f_snapshots,
    )
    failure_snapshots = dict(f_snapshots)
    missing_route = sorted(failure_snapshots)[0]
    failure_snapshots[missing_route] = None
    failure_result = read_force_summary_snapshots(failure_snapshots, f_routes)

    c_source_den = _denominator(c_reader.get("source_denominator"), "C source file")
    c_source_den["configuration_denominator"] = _denominator(
        c_reader.get("configuration_denominator"), "C planned configuration ID")
    c_source_den["draw_denominator"] = _clean(c_reader.get("draw_denominator", {}))
    f_summary_reader = f_result.get("force_summary_reader", {})
    f_diag = f_summary_reader.get("diagnostic", {})
    bridge = f_diag.get("estimator_bridge_reader", {})
    bridge_den = _denominator(bridge.get("denominator"), "F estimator-bridge source file")
    bridge_den["per_nt_spectral_coverage"] = _clean(
        bridge.get("per_nt_spectral_coverage", {}))
    q_reader = f_result.get("spectral_q_reader", {})
    spectral_den = _denominator(q_reader.get("selected_q_cell_denominator"),
                                "selected spectral q cell")
    qhx_den = _denominator(f_result.get("spectral_q_reconciliation", {}).get(
        "corner_denominator"), "selected q force corner")
    force_den = _clean(f_receipt.get("denominators", {}))

    c_status = c_result.get("status", "UNKNOWN")
    f_status = f_result.get("status", "UNKNOWN")
    flow = {
        "classification": "SYNTHETIC / NOT PRODUCTION",
        "seed_and_resampling": {
            "C_bootstrap_seed_base": selected_protocol()["finite_T_Creutz"][
                "bootstrap_seed_base"],
            "C_seed_rule": c_reader.get("resampling_protocol", {}).get("seed_rule"),
            "C_block_lengths": c_reader.get("resampling_protocol", {}).get("block_lengths"),
            "F_matrix_ids": {"Nt16": list(range(8)), "Nt32": list(range(100, 108))},
            "F_declared_draw_counts_are_fixture_receipt_values": True,
            "F_raw_matrix_entries": "all-zero synthetic placeholders; no physical spectral fit",
        },
        "lane_C_finite_T_Creutz": {
            "estimand": "finite-T Creutz ratio, R=2, T=5, selected stout kernel",
            "units": c_reader.get("interval_summary", {}).get("units", "dimensionless"),
            "status": c_status,
            "reader_status": c_reader.get("status"),
            "source_denominator": c_source_den,
            "interval_summary": _clean(c_reader.get("interval_summary", {})),
            "gate_reasons": _clean(c_result.get("reasons", [])),
            "certified": bool(c_result.get("certified", False)),
            "physical_score": c_result.get("physical_score"),
            "text_flow": "fixed C contract -> manifest + loop map + 12 paired synthetic configurations -> immutable snapshot hash checks -> recompute loop means and paired circular-block interval -> reconcile saved interval and finite-precision receipt -> evidence gate remains draft/uncertified",
        },
        "lane_F_absolute_ground_state_static_force": {
            "estimand": "absolute ground-state discrete static force; identity/stout paired reference",
            "units": "a_s*a_t*F (dimensionless lattice force)",
            "status": f_status,
            "force_summary_reader_status": f_summary_reader.get("status"),
            "force_summary_routes": _denominator(f_summary_reader.get("denominator"),
                                                   "F force-summary route"),
            "bundle_denominator": _clean(f_summary_reader.get("bundle_denominator", {})),
            "estimator_bridge_source_denominator": bridge_den,
            "matched_matrix_denominators": {
                "nt16": _denominator(bridge_den.get("per_nt_spectral_coverage", {}).get(
                    "nt16", {}).get("denominator"), "Nt=16 planned configuration ID"),
                "nt32": _denominator(bridge_den.get("per_nt_spectral_coverage", {}).get(
                    "nt32", {}).get("denominator"), "Nt=32 planned configuration ID"),
            },
            "spectral_q_denominator": spectral_den,
            "spectral_qhx_corner_denominator": qhx_den,
            "reference_force_bridge": _clean(f_diag.get("reference_force_bridge", {})),
            "force_interval_draw_denominators": force_den,
            "gate_reasons": _clean(f_result.get("reasons", [])),
            "certified": bool(f_result.get("certified", False)),
            "physical_score": f_result.get("physical_score"),
            "text_flow": "six route-bound force summaries + frozen plan + synthetic matched Nt=16/32 3x3 matrices -> derive spectral q lower constraints -> replay q/h/x and non-qhx budget declarations -> compute paired identity/stout positive-reference lower endpoint -> enforce force error budget and production gate -> keep uncertified",
        },
        "failure_handling": {
            "scenario": "one of six immutable F summary route snapshots is unavailable",
            "missing_route": missing_route,
            "reader_status": failure_result.get("status"),
            "denominator": _denominator(failure_result.get("denominator"),
                                         "F force-summary route"),
            "expected_behavior": "fail closed; do not reduce the five surviving routes as a complete six-route summary",
            "physical_score": failure_result.get("physical_score"),
        },
        "limitations": [
            "The source files and IDs are synthetic fixtures; they do not establish chain ancestry, thermalization, dependence, or coverage.",
            "C fixture claims of review and coverage are synthetic fields, not an external or authenticated review.",
            "F fixture spectral matrices contain zeros; summary/bootstrap draw denominators are declared by the fixture and the strict reader does not regenerate production draws.",
            "No GPU, QUDA, production dispatch, physical-score release, or sealed/validation/holdout input was used.",
            "A passing structural reader or positive synthetic force endpoint does not close either production gate.",
        ],
        "production_gate_closures": 0,
    }
    _write_json(output_dir / "reader_results.json", {
        "C": c_result, "F": f_result,
        "F_missing_route_negative_control": failure_result,
    })
    _write_json(output_dir / "summary.json", flow)
    per_nt_coverage = bridge_den.get("per_nt_spectral_coverage", {})
    matrix_denominators = {
        nt: per_nt_coverage.get(nt, {}).get("denominator", {})
        for nt in ("nt16", "nt32")
    }
    _figure(output_dir / "lane_denominators.png", c_source_den,
            flow["lane_F_absolute_ground_state_static_force"],
            matrix_denominators,
            {"q": spectral_den, "qhx": qhx_den},
            flow["failure_handling"]["denominator"], f_status)

    input_hashes = {
        f"C/{path.relative_to(output_dir).as_posix()}": _sha(path)
        for path in sorted(c_input.rglob("*")) if path.is_file()
    }
    input_hashes.update({
        f"F/{path.relative_to(output_dir).as_posix()}": _sha(path)
        for path in sorted(f_input.rglob("*")) if path.is_file()
    })
    source_hashes = {name: _sha(REPO_ROOT / name) for name in SOURCE_PATHS}
    manifest = {
        "schema": "wilson-synthetic-two-lane-e2e-manifest-v1",
        "classification": flow["classification"],
        "seed": flow["seed_and_resampling"],
        "reader_outputs": ["reader_results.json", "summary.json", "lane_denominators.png"],
        "source_hashes": source_hashes,
        "fixture_input_hashes": input_hashes,
        "denominators": {
            "C_source": c_source_den,
            "F_force_summary_routes": flow["lane_F_absolute_ground_state_static_force"][
                "force_summary_routes"],
            "F_estimator_bridge_sources": bridge_den,
            "F_spectral_q": spectral_den,
            "F_qhx_corners": qhx_den,
        },
        "certified": False,
        "physical_score": None,
    }
    _write_json(output_dir / "manifest.json", manifest)
    artifact_hashes = {path.relative_to(output_dir).as_posix(): _sha(path)
                       for path in sorted(output_dir.rglob("*"))
                       if path.is_file() and path.name != "artifact_hashes.json"}
    _write_json(output_dir / "artifact_hashes.json", artifact_hashes)
    readme = f"""# Wilson two-lane synthetic end-to-end reader diagnostic

**Classification: SYNTHETIC / NOT PRODUCTION.** This run uses the retained test fixtures with seed {flow['seed_and_resampling']['C_bootstrap_seed_base']} for C. It does not authenticate reviewer identity, chain independence, production coverage, or physical operator conventions.

![Lane denominators](lane_denominators.png)

## Separate text flows

- **Finite-T Creutz C lane:** {flow['lane_C_finite_T_Creutz']['text_flow']}. Reader status `{flow['lane_C_finite_T_Creutz']['reader_status']}`; gate `{c_status}`. The estimand remains finite-T, with dimensionless Creutz ratio.
- **Absolute ground-state force F lane:** {flow['lane_F_absolute_ground_state_static_force']['text_flow']}. Reader status `{f_summary_reader.get('status')}`; gate `{f_status}`. The force unit is `a_s*a_t*F`.

The gates remain separate. The image labels show valid/planned entries, while exact failed and abstained fields are in `summary.json`. C recomputes its interval from captured loop bytes. F checks route/source binding, matched matrix schema, q/h/x and force-budget arithmetic; its declared bootstrap counts are synthetic receipt fields and are not regenerated here. The negative control removes one F summary route and must abstain at 5/6 valid, 0 failed, 1 abstained. The fixture's apparent positive force bridge is not a physical lower bound.

No production gate was closed; `physical_score` remains null. See `manifest.json` for source and input SHA-256 values.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")

    # Include README in the artifact manifest without mutating any fixture input.
    artifact_hashes = {path.relative_to(output_dir).as_posix(): _sha(path)
                       for path in sorted(output_dir.rglob("*"))
                       if path.is_file() and path.name != "artifact_hashes.json"}
    _write_json(output_dir / "artifact_hashes.json", artifact_hashes)
    return flow


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True, allow_nan=False))
