"""Conditional full-fit rescue check on predeclared hybrid-trigger starts.

This is a follow-up to the initializer-only activation report. It reuses only
the exact captured open synthetic panels, then fits all three charts on every
start flagged out-of-bounds by the fixed operator-0 chart. The selected sample
is conditional on the initializer trigger and is not an independent holdout.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import cholesky

from core.source_integrity import capture_source_snapshot
from tasks.wilson_loop import f_lane_absolute_force_bootstrap_diagnostic as snapshot_writer
from tasks.wilson_loop import f_lane_pivot_chart_exact_zero_multireplicate_screen as multireplicate
from tasks.wilson_loop import f_lane_pivot_chart_fit_comparison as fit_comparison
from tasks.wilson_loop import f_lane_pivot_chart_nt32_hybrid_activation_screen as activation
from tasks.wilson_loop import f_lane_pivot_chart_nt32_hybrid_screen as hybrid_chart
from tasks.wilson_loop import f_lane_pivot_chart_nt32_initializer_screen as initializer_screen
from tasks.wilson_loop import f_lane_three_static_pivot_chart as pivot_chart
from tasks.wilson_loop import f_lane_three_static_two_vacuum_candidate as current
from tasks.wilson_loop import f_lane_two_sector_fit_candidate as two_state


TASK_DIR = Path(__file__).resolve().parent
INPUT_REPORT = TASK_DIR / "f_lane_pivot_chart_nt32_hybrid_activation_20261128_v1"
DEFAULT_OUT = TASK_DIR / "f_lane_pivot_chart_nt32_hybrid_activation_fullfit_20261128_v1"
METHODS = ("fixed_operator0", "largest_component_pivot", "adaptive_hybrid")
LABELS = {"fixed_operator0": "fixed op0", "largest_component_pivot": "global pivot",
          "adaptive_hybrid": "hybrid"}
COLORS = {"fixed_operator0": "#bd5a5a", "largest_component_pivot": "#3978a8",
          "adaptive_hybrid": "#4a9b69"}
MAX_NFEV = initializer_screen.MAX_NFEV
TOLERANCE = fit_comparison.TOLERANCE
STARTS = activation.STARTS


def _sha_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError(f"cannot write empty table: {path}")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def _parse_bool(value: str | bool) -> bool:
    if value is True or value == "True":
        return True
    if value is False or value == "False":
        return False
    raise ValueError(f"invalid activation Boolean value: {value!r}")


def _count(rows: list[dict[str, Any]]) -> dict[str, int]:
    valid = sum(bool(row["valid"]) for row in rows)
    abstained = sum(str(row["status"]).startswith("ABSTAIN") for row in rows)
    return {"planned": len(rows), "valid": valid,
            "failed": len(rows) - valid - abstained, "abstained": abstained}


def _load_panel(panel_id: str, artifact_hashes: dict[str, str]):
    root = INPUT_REPORT / "source_package" / panel_id
    names = {"manifest": "manifest.json", "raw_matrices": "raw_matrices.npz",
             "lane_contract": "lane_contract.json"}
    expected = {key: artifact_hashes[f"source_package/{panel_id}/{name}"]
                for key, name in names.items()}
    snapshot = capture_source_snapshot(
        root, expected, names, max_total_bytes=8 * 1024 * 1024,
    )
    manifest, matrices = two_state._validate_raw_snapshot(
        snapshot, manifest_name="manifest", matrix_name="raw_matrices",
        contract_name="lane_contract",
    )
    return snapshot, manifest, matrices


def _plot(path: Path, rows: list[dict[str, Any]], summary: dict[str, Any]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.7))
    methods = list(METHODS)
    x = np.arange(len(methods))
    valid = [summary["by_method"][method]["counts"]["valid"] for method in methods]
    failed = [summary["by_method"][method]["counts"]["failed"] for method in methods]
    abstained = [summary["by_method"][method]["counts"]["abstained"] for method in methods]
    axes[0].bar(x, valid, color=[COLORS[m] for m in methods], label="valid")
    axes[0].bar(x, failed, bottom=valid, color="#999999", label="failed")
    axes[0].bar(x, abstained, bottom=np.asarray(valid) + np.asarray(failed),
                color="#e1b64b", label="abstained before optimizer")
    axes[0].set_xticks(x, [LABELS[m] for m in methods])
    axes[0].set_ylim(0, summary["fit_denominator"]["planned"] / len(methods) + 1)
    axes[0].set_ylabel("fits / 30 triggered starts")
    axes[0].set_title("Conditional completion; all triggered starts")
    axes[0].legend(frameon=False, fontsize=8)

    grouped: dict[tuple[str, int, int], dict[str, dict[str, Any]]] = {}
    for row in rows:
        key = (str(row["panel_id"]), int(row["seed"]), int(row["start_index"]))
        grouped.setdefault(key, {})[str(row["method"])] = row
    for method in METHODS:
        ys, xs = [], []
        for index, group in enumerate(grouped.values()):
            row = group.get(method)
            if row and row.get("force_error") is not None:
                ys.append(float(row["force_error"]))
                xs.append(index + (METHODS.index(method) - 1) * 0.16)
        if ys:
            axes[1].scatter(xs, ys, color=COLORS[method], s=22, label=LABELS[method])
    axes[1].set_yscale("log")
    axes[1].set_xlabel("triggered panel/start pair (order fixed by seed/noise/start)")
    axes[1].set_ylabel("absolute toy-force point error (lattice units)")
    axes[1].set_title("Valid fits only; descriptive truth error")
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("Hybrid chart rescue check; initializer-triggered subset only")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def _write_readme(path: Path, summary: dict[str, Any]) -> None:
    rows = [
        "# Conditional full-fit check for Nt32 hybrid-chart triggers",
        "",
        "**Classification:** post-screen, initializer-selected synthetic feasibility case series; not an independent holdout, coverage study or chart ranking.",
        "",
        "![Conditional hybrid chart results](hybrid_activation_fullfit.png)",
        "",
        "## Frozen data flow",
        "",
        "`verify the activation report artifact hashes -> select every start already flagged fixed-op0 out-of-bounds -> recapture and validate those panels -> rerun matched-Nt32 initializer to reconstruct the same starts -> compare fixed/global-pivot/hybrid on identical covariance and bounds -> retain every planned outcome`.",
        "",
        f"The selection comprises **{summary['active_panel_denominator']['planned']} panels** and **{summary['active_start_denominator']['planned']} starts**, all selected by the previously declared `log|Z0| < -12` chart-bound rule. It is conditional on initializer behavior and reuses the same 24-panel synthetic report; these results are not independent confirmation. The full-fit objective is the finite-`N_t` 2-vacuum × 3-static model with 96 ordered blocks, AR(1) `rho=0.5`, three paired starts, regularized full covariance, analytic chart Jacobians, TRF, `x_scale=jac`, `{MAX_NFEV}` function-evaluation cap and `67/67` rank validity rule.",
        "",
        "| Chart | Planned | Valid | Failed | Abstained | Median valid-fit absolute force error |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for method in METHODS:
        item = summary["by_method"][method]
        counts = item["counts"]
        error = item["median_valid_force_error_lattice_units"]
        rows.append(f"| {LABELS[method]} | {counts['planned']} | {counts['valid']} | {counts['failed']} | {counts['abstained']} | {'n/a' if error is None else f'`{error:.6g}`'} |")
    rows += [
        "",
        f"**Predeclared gate:** `{summary['predeclared_gate']['status']}`. Reasons: {'; '.join(summary['predeclared_gate']['reasons']) if summary['predeclared_gate']['reasons'] else 'none'}. A pass only retains hybrid as a conditional numerical rescue candidate; it does not promote it as the primary chart. Force errors compare against the known toy truth and are not uncertainty intervals.",
        "",
        f"Initializer reconstruction matched the retained activation amplitudes to a maximum absolute difference of `{summary['initializer_reconstruction']['maximum_abs_difference']:.3g}`; all three chart encodings preserved the model to a maximum absolute difference of `{summary['chart_model_equivalence']['maximum_abs_difference']:.3g}`. Source-package capture was **{summary['source_capture_denominator']['valid']}/{summary['source_capture_denominator']['planned']}**. See `fit_results.csv` for all **{summary['fit_denominator']['planned']}** planned rows, including fixed-chart abstentions, solver statuses, ranks, conditions and fit costs.",
        "",
        "No production or sealed data, GPU or QUDA was used. The synthetic exact-zero generator, selected panel set, point errors and small conditional denominator cannot establish physical overlap support, profile coverage, force uncertainty, q/h/x contamination bounds or production behavior. Wilson C finite-`T` Creutz and F ground-state force remain separate; both lanes are `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`.",
        "",
    ]
    path.write_text("\n".join(rows), encoding="utf-8")


def _source_paths() -> dict[str, Path]:
    return {
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_activation_fullfit.py": Path(__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_activation_screen.py": Path(activation.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_screen.py": Path(hybrid_chart.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_initializer_screen.py": Path(initializer_screen.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_exact_zero_multireplicate_screen.py": Path(multireplicate.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_exact_zero_screen.py": Path(multireplicate.exact_zero.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_fit_comparison.py": Path(fit_comparison.__file__),
        "tasks/wilson_loop/f_lane_three_static_pivot_chart.py": Path(pivot_chart.__file__),
        "tasks/wilson_loop/f_lane_three_static_two_vacuum_candidate.py": Path(current.__file__),
        "tasks/wilson_loop/f_lane_two_sector_fit_candidate.py": Path(two_state.__file__),
        "tasks/wilson_loop/f_lane_absolute_force_bootstrap_diagnostic.py": Path(snapshot_writer.__file__),
        "tasks/wilson_loop/lane_contract_v2.json": TASK_DIR / "lane_contract_v2.json",
        "core/source_integrity.py": REPO_ROOT / "core/source_integrity.py",
        "core/npz_safety.py": REPO_ROOT / "core/npz_safety.py",
    }


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    fit_comparison.MAX_NFEV = MAX_NFEV
    input_manifest_path = INPUT_REPORT / "artifact_hashes.json"
    input_artifact_hashes = json.loads(input_manifest_path.read_text(encoding="utf-8"))
    input_manifest_sha256 = _sha_file(input_manifest_path)
    # Fail closed if any upstream byte has changed since its own report.
    for relative, expected in input_artifact_hashes.items():
        source = INPUT_REPORT / relative
        if not source.is_file() or _sha_file(source) != expected:
            raise ValueError(f"activation input artifact does not match its report digest: {relative}")
    panels = _read_csv(INPUT_REPORT / "panel_activation.csv")
    starts = _read_csv(INPUT_REPORT / "start_activation.csv")
    if len(panels) != len(activation.SEEDS) * len(activation.NOISE_LEVELS):
        raise ValueError("activation panel denominator differs from its frozen plan")
    active_starts = [row for row in starts if _parse_bool(row["fixed_out_of_bounds"])]
    panel_ids = sorted({row["panel_id"] for row in active_starts})
    if len(active_starts) != 30 or len(panel_ids) != 10:
        raise ValueError(f"frozen activation trigger denominator changed: {len(active_starts)} starts, {len(panel_ids)} panels")
    if any(not _parse_bool(row["initializer_all_radii_valid"]) for row in active_starts):
        raise ValueError("cannot run conditional fits for panels with an invalid initializer")

    _write_json(out / "protocol.json", {
        "schema": "wilson-f-nt32-hybrid-activation-conditional-fullfit-v1",
        "classification": "post-screen conditional synthetic chart feasibility case series; not independent confirmation",
        "input_report": INPUT_REPORT.name,
        "input_artifact_manifest_sha256": input_manifest_sha256,
        "selection": "all and only start rows with fixed_out_of_bounds=True in the completed activation report; selection occurs before any full-fit outcome",
        "selected_panel_count": len(panel_ids), "selected_start_count": len(active_starts),
        "selected_panel_ids": panel_ids,
        "methods": {"fixed_operator0": "same fixed-op0 start; out-of-bounds starts abstain before optimizer",
                    "largest_component_pivot": "global largest-magnitude component pivot",
                    "adaptive_hybrid": "keep op0 if log|Z0| >= -12, otherwise per-transition largest component; map held fixed"},
        "initializer": "rerun the captured matched-Nt32 per-R three-state GLS initializer; compare target amplitudes to retained activation CSV",
        "shared_objective": "full finite-Nt two-vacuum x three-static GLS fit; identical panel mean/covariance, bounds and three starts",
        "solver": f"TRF, analytic chart-specific Jacobian, x_scale=jac, max_nfev={MAX_NFEV}, ftol=xtol=gtol={TOLERANCE}",
        "validity": "solver success, finite fit, numerical Jacobian rank 67/67; preserve failed and abstained rows",
        "gate": "hybrid must have valid count >= global pivot, median valid-fit absolute toy-force error <= global pivot, and max-nfev failure count <= global pivot on this conditional set; passing retains only a rescue candidate",
        "not_claimed": ["independent replication", "unconditional chart ranking", "profile/interval coverage", "physical overlap floor", "production performance", "physical force uncertainty"],
        "physical_score": None, "certified": False,
    })
    _write_json(out / "execution_status.json", {
        "schema": "wilson-f-nt32-hybrid-conditional-fit-execution-v1",
        "status": "RUNNING", "planned_panels": len(panel_ids), "completed_panels": 0,
        "planned_initializer_fits": len(panel_ids) * len(two_state.R_VALUES),
        "completed_initializer_fits": 0, "planned_fits": len(active_starts) * len(METHODS),
        "completed_fits": 0, "error": None,
    })
    progress_path = out / "execution_progress.jsonl"
    progress_path.write_text("", encoding="utf-8")

    raw_copy_dir = out / "source_package"
    raw_copy_dir.mkdir()

    fit_rows: list[dict[str, Any]] = []
    capture_rows: list[dict[str, Any]] = []
    initializer_rows: list[dict[str, Any]] = []
    panel_summaries: list[dict[str, Any]] = []
    reconstruction_differences: list[float] = []
    status_path = out / "execution_status.json"
    truth_force = float(multireplicate.exact_zero._generate_matrices(activation.SEEDS[0])[1][
        "truth_absolute_force_lattice_units"])
    try:
        for panel_index, panel_id in enumerate(panel_ids):
            snapshot, manifest, matrices = _load_panel(panel_id, input_artifact_hashes)
            capture_rows.extend({
                "panel_id": panel_id, "source_name": name, "status": entry["status"],
                "expected_sha256": entry["expected_sha256"],
                "observed_sha256": entry["observed_sha256"],
            } for name, entry in snapshot.capture_entries.items())
            for name, filename in (("manifest", "manifest.json"),
                                   ("raw_matrices", "raw_matrices.npz"),
                                   ("lane_contract", "lane_contract.json")):
                destination = raw_copy_dir / panel_id / filename
                destination.parent.mkdir(parents=True, exist_ok=True)
                destination.write_bytes(snapshot.read_bytes(name))

            static, overlaps, receipts = initializer_screen._fit_nt32_initializer(matrices)
            initializer_rows.extend({"panel_id": panel_id, **receipt} for receipt in receipts)
            if static is None or overlaps is None:
                raise ValueError(f"matched-Nt32 initializer failed for selected panel {panel_id}")
            expected_target = float(next(row["initializer_target_operator0_abs"] for row in panels
                                         if row["panel_id"] == panel_id))
            observed_target = float(abs(overlaps[0][2, 0]))
            reconstruction_difference = abs(expected_target - observed_target)
            reconstruction_differences.append(reconstruction_difference)
            if reconstruction_difference > 1e-12 * max(1.0, expected_target):
                raise ValueError(f"reconstructed initializer differs from retained target for {panel_id}")

            observed = two_state._observed_vectors(matrices)
            mean = observed.mean(axis=0)
            covariance, covariance_diagnostics = two_state._regularized_mean_covariance(observed)
            covariance_cholesky = cholesky(covariance, lower=True, check_finite=True)
            lower, upper = fit_comparison._bounds()
            selected_panel_starts = [row for row in active_starts if row["panel_id"] == panel_id]
            panel_fit_rows: list[dict[str, Any]] = []
            for trigger in selected_panel_starts:
                start_index = int(trigger["start_index"])
                epsilon, excited_scale = STARTS[start_index]
                fixed = current._initial_parameters(static, overlaps, epsilon, excited_scale)
                global_start, global_map = pivot_chart.encode_current_parameters(fixed)
                hybrid_start, hybrid_map, details = hybrid_chart.encode_hybrid_chart(fixed)
                fixed_oob = bool(np.any(fixed < lower) or np.any(fixed > upper))
                if not fixed_oob:
                    raise ValueError(f"activation trigger no longer matches reconstructed fixed start: {panel_id}/{start_index}")
                chart_differences = {
                    "global": float(np.max(np.abs(current._model_vectors(fixed)
                                                  - pivot_chart.model_vectors(global_start, global_map)))),
                    "hybrid": float(np.max(np.abs(current._model_vectors(fixed)
                                                  - pivot_chart.model_vectors(hybrid_start, hybrid_map)))),
                }
                if max(chart_differences.values()) > 2e-12:
                    raise ValueError(f"chart re-encoding changes the model for {panel_id}/{start_index}")
                initial_by_method = {
                    "fixed_operator0": ("fixed_operator0", fixed, None),
                    "largest_component_pivot": ("largest_component_pivot", global_start, global_map),
                    "adaptive_hybrid": ("largest_component_pivot", hybrid_start, hybrid_map),
                }
                for method in METHODS:
                    solver_method, initial, pivot_map = initial_by_method[method]
                    result = fit_comparison._run_one(
                        solver_method, initial, pivot_map, mean,
                        covariance_cholesky, lower, upper,
                    )
                    force = result.get("force")
                    row = {
                        "panel_id": panel_id, "split_id": manifest["split_id"],
                        "seed": int(trigger["seed"]),
                        "relative_noise": float(trigger["relative_noise"]),
                        "start_index": start_index, "method": method,
                        "initializer_target_operator0_abs": observed_target,
                        "fixed_start_out_of_bounds": fixed_oob,
                        "hybrid_alternate_pivot_count": int(details["alternate_pivot_count"]),
                        "initial_model_max_abs_difference": chart_differences["global" if method == "largest_component_pivot" else "hybrid"]
                            if method != "fixed_operator0" else 0.0,
                        "covariance_condition_number": covariance_diagnostics["condition_number"],
                        "truth_absolute_force_lattice_units": truth_force,
                        "force_error": abs(float(force) - truth_force) if force is not None else None,
                        **result,
                    }
                    fit_rows.append(row)
                    panel_fit_rows.append(row)
                    with progress_path.open("a", encoding="utf-8") as stream:
                        stream.write(json.dumps({
                            "completed_fits": len(fit_rows), "planned_fits": len(active_starts) * len(METHODS),
                            "panel_id": panel_id, "start_index": start_index,
                            "method": method, "status": result["status"], "valid": bool(result["valid"]),
                        }, sort_keys=True) + "\n")
                _write_csv(out / "fit_results.csv", fit_rows)
            for method in METHODS:
                selected = [row for row in panel_fit_rows if row["method"] == method]
                panel_summaries.append({"panel_id": panel_id, "method": method, **_count(selected)})
            status = json.loads(status_path.read_text(encoding="utf-8"))
            status.update({"completed_panels": panel_index + 1,
                           "completed_initializer_fits": len(initializer_rows),
                           "completed_fits": len(fit_rows)})
            _write_json(status_path, status)
            _write_csv(out / "source_capture.csv", capture_rows)
            _write_csv(out / "nt32_initializer_fits.csv", initializer_rows)
    except Exception as exc:
        status = json.loads(status_path.read_text(encoding="utf-8"))
        status.update({"status": "ABORTED_DURING_RUN", "error": f"{type(exc).__name__}: {exc}",
                       "completed_fits": len(fit_rows)})
        _write_json(status_path, status)
        raise

    by_method: dict[str, Any] = {}
    for method in METHODS:
        selected = [row for row in fit_rows if row["method"] == method]
        errors = [float(row["force_error"]) for row in selected if row["valid"] and row["force_error"] is not None]
        by_method[method] = {
            "counts": _count(selected),
            "median_valid_force_error_lattice_units": float(np.median(errors)) if errors else None,
            "max_nfev_failure_count": sum(not row["valid"] and int(row.get("nfev") or 0) >= MAX_NFEV for row in selected),
            "median_solver_evaluations": float(np.median([row["solver_evaluations"] for row in selected if row["valid"]])) if errors else None,
        }
    common = {}
    groups: dict[tuple[str, int], dict[str, dict[str, Any]]] = {}
    for row in fit_rows:
        groups.setdefault((row["panel_id"], row["start_index"]), {})[row["method"]] = row
    common_errors = [
        abs(float(group["adaptive_hybrid"]["force_error"]) - float(group["largest_component_pivot"]["force_error"]))
        for group in groups.values()
        if group["adaptive_hybrid"]["valid"] and group["largest_component_pivot"]["valid"]
        and group["adaptive_hybrid"]["force_error"] is not None
        and group["largest_component_pivot"]["force_error"] is not None
    ]
    common["hybrid_vs_global_pivot_absolute_force_error_difference"] = {
        "planned_pairs": len(groups), "valid_pairs": len(common_errors),
        "median_absolute_difference_lattice_units": float(np.median(common_errors)) if common_errors else None,
    }
    reasons = []
    if by_method["adaptive_hybrid"]["counts"]["valid"] < by_method["largest_component_pivot"]["counts"]["valid"]:
        reasons.append("hybrid has fewer valid fits than global pivot on the trigger-selected set")
    hybrid_error = by_method["adaptive_hybrid"]["median_valid_force_error_lattice_units"]
    global_error = by_method["largest_component_pivot"]["median_valid_force_error_lattice_units"]
    if hybrid_error is None or global_error is None or hybrid_error > global_error:
        reasons.append("hybrid median valid-fit toy-force error is not no-worse than global pivot")
    if by_method["adaptive_hybrid"]["max_nfev_failure_count"] > by_method["largest_component_pivot"]["max_nfev_failure_count"]:
        reasons.append("hybrid has more max-nfev failures than global pivot")
    summary = {
        "schema": "wilson-f-nt32-hybrid-activation-conditional-fullfit-summary-v1",
        "status": "CONDITIONAL_SYNTHETIC_FULLFIT_COMPLETE", "certified": False,
        "classification": "initializer-triggered conditional synthetic chart feasibility case series",
        "active_panel_denominator": {"planned": len(panel_ids), "valid": len(panel_ids), "failed": 0, "abstained": 0},
        "active_start_denominator": {"planned": len(active_starts), "valid": len(active_starts), "failed": 0, "abstained": 0},
        "source_capture_denominator": {"planned": len(capture_rows), "valid": sum(row["status"] == "valid" for row in capture_rows),
                                       "failed": sum(row["status"] == "failed" for row in capture_rows),
                                       "abstained": sum(row["status"] == "abstained" for row in capture_rows)},
        "initializer_denominator": {"planned": len(initializer_rows), "valid": sum(row["status"] == "VALID" for row in initializer_rows),
                                    "failed": sum(row["status"] != "VALID" for row in initializer_rows)},
        "fit_denominator": {"planned": len(fit_rows), "valid": sum(row["valid"] for row in fit_rows),
                            "failed": sum(not row["valid"] and not str(row["status"]).startswith("ABSTAIN") for row in fit_rows),
                            "abstained": sum(str(row["status"]).startswith("ABSTAIN") for row in fit_rows)},
        "by_method": by_method, "by_panel": panel_summaries,
        "initializer_reconstruction": {"maximum_abs_difference": max(reconstruction_differences)},
        "chart_model_equivalence": {"maximum_abs_difference": max(
            float(row["initial_model_max_abs_difference"]) for row in fit_rows)},
        "paired_comparison": common,
        "predeclared_gate": {"status": "RETAIN_AS_RESCUE_CANDIDATE" if not reasons else "NO_PRIMARY_PROMOTION",
                             "reasons": reasons},
        "input_report_artifact_manifest_sha256": input_manifest_sha256,
        "truth_absolute_force_lattice_units": truth_force,
        "physical_score": None,
        "scope_limits": ["30 starts selected by fixed-chart initializer trigger from the prior 24-panel report",
                         "same synthetic panel report; conditional sample, not independent confirmation",
                         "point-force errors are not uncertainty intervals or coverage",
                         "no production/sealed inputs, GPU or QUDA"],
    }
    _write_json(out / "summary.json", summary)
    _write_csv(out / "source_capture.csv", capture_rows)
    _write_csv(out / "nt32_initializer_fits.csv", initializer_rows)
    _write_csv(out / "fit_results.csv", fit_rows)
    _write_csv(out / "panel_summary.csv", panel_summaries)
    _write_json(out / "input_artifact_manifest.json", input_artifact_hashes)
    _plot(out / "hybrid_activation_fullfit.png", fit_rows, summary)
    _write_readme(out / "README.md", summary)
    source_paths = _source_paths()
    _write_json(out / "source_hashes.json", {name: _sha_file(source) for name, source in source_paths.items()})
    artifacts = [path for path in out.rglob("*") if path.is_file()
                 and path.name not in {"artifact_hashes.json", "execution_status.json"}]
    _write_json(out / "artifact_hashes.json", {
        path.relative_to(out).as_posix(): _sha_file(path) for path in sorted(artifacts)
    })
    status = json.loads(status_path.read_text(encoding="utf-8"))
    status.update({"status": "COMPLETE", "error": None})
    _write_json(status_path, status)
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args(argv)
    print(json.dumps(build(args.output), indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
