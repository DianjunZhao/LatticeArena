"""Measure how often exact-zero Nt32 starts activate the hybrid chart rule."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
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

from tasks.wilson_loop import f_lane_absolute_force_bootstrap_diagnostic as snapshot_writer
from tasks.wilson_loop import f_lane_pivot_chart_exact_zero_multireplicate_screen as multireplicate
from tasks.wilson_loop import f_lane_pivot_chart_fit_comparison as fit_comparison
from tasks.wilson_loop import f_lane_pivot_chart_nt32_hybrid_screen as hybrid_chart
from tasks.wilson_loop import f_lane_pivot_chart_nt32_initializer_screen as initializer_screen
from tasks.wilson_loop import f_lane_three_static_pivot_chart as pivot_chart
from tasks.wilson_loop import f_lane_three_static_two_vacuum_candidate as current
from tasks.wilson_loop import f_lane_two_sector_fit_candidate as two_state


TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "f_lane_pivot_chart_nt32_hybrid_activation_20261128_v1"
SEEDS = tuple(range(202611281600, 202611281612))
NOISE_LEVELS = (0.0003, 0.003)
STARTS = initializer_screen.STARTS
N_BLOCKS = multireplicate.N_BLOCKS
AR1_RHO = multireplicate.AR1_RHO
INITIALIZER_FLOOR = 1e-8
FIXED_FIT_LOG_FLOOR = -12.0
FIXED_FIT_FLOOR = float(np.exp(FIXED_FIT_LOG_FLOOR))


def _sha_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError(f"cannot write empty table: {path}")
    names = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=names, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _is_initializer_floor_hit(value: float | None) -> bool:
    return bool(value is not None and math.isfinite(value)
                and value <= INITIALIZER_FLOOR * (1.0 + 1e-6))


def _wilson_interval(successes: int, trials: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if isinstance(successes, bool) or isinstance(trials, bool) or trials <= 0 or not 0 <= successes <= trials:
        raise ValueError("Wilson interval requires integer successes within a positive trial count")
    p = successes / trials
    denominator = 1.0 + z * z / trials
    center = (p + z * z / (2.0 * trials)) / denominator
    half = z * math.sqrt(p * (1.0 - p) / trials + z * z / (4.0 * trials * trials)) / denominator
    return max(0.0, center - half), min(1.0, center + half)


def _plot(path: Path, panel_rows: list[dict[str, Any]], start_rows: list[dict[str, Any]],
          by_noise: dict[str, Any]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.6))
    colors = {NOISE_LEVELS[0]: "#3978a8", NOISE_LEVELS[1]: "#d07a2d"}
    noise_x = {noise: index for index, noise in enumerate(NOISE_LEVELS)}
    for noise in NOISE_LEVELS:
        # CSV readers return strings. Normalize the two plotting coordinates
        # here so report-only recovery from retained rows is deterministic.
        selected = [row for row in panel_rows if float(row["relative_noise"]) == noise
                    and row["initializer_status"] == "VALID"]
        xs = [noise_x[noise] + (SEEDS.index(int(row["seed"])) - (len(SEEDS) - 1) / 2) * 0.018
              for row in selected]
        ys = [float(row["initializer_target_operator0_abs"]) for row in selected]
        axes[0].scatter(xs, ys,
                        color=colors[noise], s=24, label=f"noise={noise:g}")
    axes[0].axhline(INITIALIZER_FLOOR, color="#777777", linestyle=":",
                    label="Nt32 initializer floor 1e-8")
    axes[0].axhline(FIXED_FIT_FLOOR, color="#222222", linestyle="--",
                    label=r"fixed full-fit floor $e^{-12}$")
    axes[0].set_yscale("log")
    axes[0].set_xticks(range(len(NOISE_LEVELS)), [f"{noise:g}" for noise in NOISE_LEVELS])
    axes[0].set_xlabel("relative matrix noise")
    axes[0].set_ylabel(r"matched-$N_t=32$ initialized target $|Z_0|$")
    axes[0].set_title("Zero-truth initializer values")
    axes[0].legend(frameon=False, fontsize=7)

    x = np.arange(len(NOISE_LEVELS))
    width = 0.32
    for offset, column, label, color in (
        (-width / 2, "fixed_out_of_bounds", "fixed starts out of bounds", "#bd5a5a"),
        (width / 2, "hybrid_alternate_pivot_starts", "hybrid starts with pivot switch", "#4a9b69"),
    ):
        axes[1].bar(x + offset, [by_noise[f"{noise:g}"][column] for noise in NOISE_LEVELS],
                    width, label=label, color=color)
    axes[1].set_xticks(x, [f"{noise:g}" for noise in NOISE_LEVELS])
    axes[1].set_ylabel("starts / 36 planned")
    axes[1].set_title("Does the hybrid trigger on these starts?")
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("Initializer-only activation audit; no full optimizer fits")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def _write_readme(path: Path, summary: dict[str, Any]) -> None:
    rows = [
        "# Exact-zero matched-Nt32 hybrid activation audit",
        "",
        "**Classification:** 24 fresh synthetic panels; initializer/bounds activation only. No full-fit optimizer was run.",
        "",
        "![Hybrid activation frequency](hybrid_activation.png)",
        "",
        "## Frozen data flow",
        "",
        "`predeclared 12 seed IDs x two noise levels -> scale the same standardized Hermitian AR(1) panel for each seed -> hash/capture raw matrices, manifest and lane contract -> fit Nt=32 per-R three-state initializer -> re-encode all three frozen starts in fixed/global-pivot/hybrid charts -> count target floor hits and out-of-bounds starts only`.",
        "",
        "The injected truth has exact `Z_0(R=2,m=0,n=2)=0`. Each seed contributes a paired low-noise (`0.0003`) and reference-noise (`0.003`) panel, each with 96 ordered blocks and AR(1) `rho=0.5`. The initializer reads only the captured `N_t=32`, `T=3…7` matrices. No exact truth enters the initializer or chart choice. The fixed chart bound is `log|Z_0| >= -12` (`6.144e-6`); the `N_t=32` positive overlap floor is `1e-8`.",
        "",
        "| Relative noise | Panels | Initializers valid / planned | Target at initializer floor | Fixed starts out of bounds / 36 | Hybrid starts with alternate pivot / 36 | Wilson 95% interval for floor-hit fraction |",
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for noise in NOISE_LEVELS:
        item = summary["by_noise"][f"{noise:g}"]
        ci = item["floor_hit_fraction_wilson_95"]
        rows.append(
            f"| {noise:g} | {item['panel_count']} | {item['initializer_valid']}/{item['initializer_planned']} | {item['initializer_floor_hits']}/{item['panel_count']} | {item['fixed_out_of_bounds']}/36 | {item['hybrid_alternate_pivot_starts']}/36 | [`{ci[0]:.3f}`, `{ci[1]:.3f}`] |"
        )
    rows += [
        "",
        f"Source capture: **{summary['source_capture_denominator']['valid']}/{summary['source_capture_denominator']['planned']}** files; all per-panel data are retained under `source_package/`. The floor-hit Wilson intervals are descriptive Monte Carlo summaries for this chosen toy generator only; they are not physical coverage, a production overlap prior, or an independent-data guarantee. Full fits, profile intervals and force estimates are intentionally absent.",
        "",
        "If the `N_t=32` estimates rarely hit their own floor and fixed starts remain within the full-fit bound, the hybrid rescue branch is dormant under this initializer and should not be promoted on the basis of exact-zero truth alone. If out-of-domain starts do appear, this report identifies those seed IDs for a separately frozen paired full-fit study; do not select extra seeds after seeing which ones activate the branch.",
        "",
        "No production or sealed input, GPU or QUDA was used. Wilson C finite-`T` Creutz and F ground-state force remain separate and uncertified; both lanes are `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`.",
        "",
        "Report-finalization recovery: the first attempt stopped while rendering the plot because it indexed a non-existent CSV field. The 24 panel rows, 48 initializer receipts, 72 start rows and 72 source-capture rows had already been written. This report was regenerated from those retained files; no panel or initializer fit was rerun. See `execution_recovery.json` for the recovery receipt.",
        "",
    ]
    path.write_text("\n".join(rows), encoding="utf-8")


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def _source_paths() -> dict[str, Path]:
    return {
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_activation_screen.py": Path(__file__),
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


def finalize_existing(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    """Build report-only products from retained rows without rerunning fits."""
    out = Path(output)
    required = ("summary.json", "panel_activation.csv", "nt32_initializer_fits.csv",
                "start_activation.csv", "source_capture.csv", "execution_status.json")
    missing = [name for name in required if not (out / name).is_file()]
    if missing:
        raise FileNotFoundError(f"cannot finalize incomplete activation screen: {missing}")

    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    panel_rows = _read_csv(out / "panel_activation.csv")
    initializer_rows = _read_csv(out / "nt32_initializer_fits.csv")
    start_rows = _read_csv(out / "start_activation.csv")
    capture_rows = _read_csv(out / "source_capture.csv")
    expected = {
        "panel_activation.csv": len(SEEDS) * len(NOISE_LEVELS),
        "nt32_initializer_fits.csv": len(SEEDS) * len(NOISE_LEVELS) * len(two_state.R_VALUES),
        "start_activation.csv": len(SEEDS) * len(NOISE_LEVELS) * len(STARTS),
        "source_capture.csv": len(SEEDS) * len(NOISE_LEVELS) * 3,
    }
    observed = {
        "panel_activation.csv": len(panel_rows),
        "nt32_initializer_fits.csv": len(initializer_rows),
        "start_activation.csv": len(start_rows),
        "source_capture.csv": len(capture_rows),
    }
    if observed != expected:
        raise ValueError(f"retained row denominators do not match plan: {observed} != {expected}")
    if any(row["initializer_status"] != "VALID" for row in panel_rows):
        raise ValueError("report finalization requires every planned initializer to have a panel row")
    if any(row["status"] != "VALID" for row in initializer_rows):
        raise ValueError("report finalization requires all retained per-R initializer fits to be valid")
    if any(row["status"] != "valid" for row in capture_rows):
        raise ValueError("report finalization refuses failed or abstained source captures")

    # Recompute the activation summaries from serialized rows and compare them
    # with the saved summary before using it to draw the report.
    def parse_bool(value: str) -> bool:
        if value == "True":
            return True
        if value == "False":
            return False
        raise ValueError(f"invalid Boolean value in retained CSV: {value!r}")

    for noise in NOISE_LEVELS:
        key = f"{noise:g}"
        panels = [row for row in panel_rows if float(row["relative_noise"]) == noise]
        starts = [row for row in start_rows if float(row["relative_noise"]) == noise]
        floors = sum(parse_bool(row["initializer_floor_hit"]) for row in panels)
        fixed_oob = sum(parse_bool(row["fixed_out_of_bounds"]) for row in starts)
        hybrid_switches = sum(int(row["hybrid_alternate_pivot_count"]) > 0 for row in starts)
        saved = summary["by_noise"][key]
        if (floors != saved["initializer_floor_hits"]
                or fixed_oob != saved["fixed_out_of_bounds"]
                or hybrid_switches != saved["hybrid_alternate_pivot_starts"]):
            raise ValueError(f"retained rows disagree with saved summary for relative noise {key}")

    _plot(out / "hybrid_activation.png", panel_rows, start_rows, summary["by_noise"])
    recovery = {
        "schema": "wilson-f-nt32-hybrid-activation-recovery-v1",
        "status": "REPORT_FINALIZED_FROM_RETAINED_ROWS",
        "initial_render_error": "KeyError: 'target_operator0_abs' (field absent from panel_activation.csv)",
        "completed_panels": len(panel_rows),
        "completed_initializer_fits": len(initializer_rows),
        "retained_start_rows": len(start_rows),
        "valid_source_capture_rows": len(capture_rows),
        "fit_or_panel_rerun": False,
        "recovery_actions": ["normalize CSV-serialized numeric fields in plot reader",
                             "regenerate plot and README from retained CSV/JSON rows",
                             "recompute source and artifact SHA-256 manifests"],
        "physical_score": None,
        "certified": False,
    }
    _write_json(out / "execution_recovery.json", recovery)
    _write_readme(out / "README.md", summary)
    _write_json(out / "source_hashes.json", {
        name: _sha_file(path) for name, path in _source_paths().items()
    })
    artifacts = [path for path in out.rglob("*") if path.is_file()
                 and path.name not in {"artifact_hashes.json", "execution_status.json"}]
    _write_json(out / "artifact_hashes.json", {
        path.relative_to(out).as_posix(): _sha_file(path) for path in sorted(artifacts)
    })
    status_path = out / "execution_status.json"
    status = json.loads(status_path.read_text(encoding="utf-8"))
    status.update({"status": "COMPLETE_RECOVERED_REPORT_FINALIZATION", "error": None,
                   "report_recovered_from_retained_rows": True})
    _write_json(status_path, status)
    return {"summary": summary, "recovery": recovery, "row_counts": observed}


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    fit_comparison.MAX_NFEV = initializer_screen.MAX_NFEV
    protocol = {
        "schema": "wilson-f-nt32-hybrid-activation-audit-v1",
        "classification": "fresh synthetic initializer/bounds activation audit; no full fit",
        "truth": "exact Z0(R=2,m=0,n=2)=0; positive-spectrum finite-Nt 2-vacuum x 3-static toy",
        "seeds": list(SEEDS), "noise_levels": list(NOISE_LEVELS),
        "paired_noise_rule": "same exact-zero standardized AR(1) noise panel per seed, linearly scaled to 0.0003 and 0.003",
        "blocks_per_panel": N_BLOCKS, "within_panel_ordered_block_rho": AR1_RHO,
        "initializer": "matched Nt=32 only, T=3..7, per-R three-static-state three-operator GLS fit",
        "start_epsilon_and_excited_scales": [list(row) for row in STARTS],
        "fixed_chart_log_amplitude_lower_bound": FIXED_FIT_LOG_FLOOR,
        "hybrid_selection_rule": "keep op0 when initializer log|Z0| >= -12; otherwise use largest-magnitude component; pivot map held fixed",
        "primary_outputs": ["floor-hit panel frequency", "fixed-coordinate out-of-bounds starts", "hybrid alternate-pivot starts", "initializer rank/condition and complete denominators"],
        "not_claimed": ["optimizer completion", "force coverage", "physical overlap support", "production behavior", "physical score"],
        "physical_score": None, "certified": False,
    }
    _write_json(out / "protocol.json", protocol)
    _write_json(out / "execution_status.json", {
        "schema": "wilson-f-nt32-hybrid-activation-execution-v1", "status": "RUNNING",
        "planned_panels": len(SEEDS) * len(NOISE_LEVELS), "completed_panels": 0,
        "planned_initializer_fits": len(SEEDS) * len(NOISE_LEVELS) * len(two_state.R_VALUES),
        "completed_initializer_fits": 0, "error": None,
    })
    progress = out / "execution_progress.jsonl"
    progress.write_text("", encoding="utf-8")
    contract_bytes = (TASK_DIR / "lane_contract_v2.json").read_bytes()
    means = multireplicate._mean_matrices()
    base_panels = {seed: multireplicate.exact_zero._generate_matrices(seed)[0] for seed in SEEDS}
    lower, upper = fit_comparison._bounds()
    panel_rows: list[dict[str, Any]] = []
    initializer_rows: list[dict[str, Any]] = []
    start_rows: list[dict[str, Any]] = []
    capture_rows: list[dict[str, Any]] = []
    progress_status_path = out / "execution_status.json"
    completed_panels = 0
    try:
        for noise in NOISE_LEVELS:
            for seed in SEEDS:
                panel_id = f"noise_{noise:g}_seed_{seed}"
                matrices = multireplicate._noise_scaled_panel(seed, noise, base_panels[seed], means)
                panel_dir = out / "source_package" / panel_id
                snapshot, input_hashes = snapshot_writer._snapshot_from_matrices(
                    panel_dir, matrices, contract_bytes,
                    f"F-synthetic-open-exact-zero-activation-{noise:g}-{seed}",
                )
                manifest, captured = two_state._validate_raw_snapshot(
                    snapshot, manifest_name="manifest", matrix_name="raw_matrices",
                    contract_name="lane_contract",
                )
                if not np.array_equal(matrices, captured):
                    raise ValueError(f"captured raw matrices differ from generated panel {panel_id}")
                capture_rows.extend({
                    "panel_id": panel_id, "source_name": name, "status": entry["status"],
                    "expected_sha256": entry["expected_sha256"],
                    "observed_sha256": entry["observed_sha256"],
                } for name, entry in snapshot.capture_entries.items())
                static, overlaps, receipts = initializer_screen._fit_nt32_initializer(captured)
                initializer_rows.extend({"panel_id": panel_id, "seed": seed,
                                         "relative_noise": noise, **receipt} for receipt in receipts)
                init_valid = static is not None and overlaps is not None
                target_abs = float(abs(overlaps[0][2, 0])) if init_valid else None
                target_floor = _is_initializer_floor_hit(target_abs)
                fixed_oob_starts = 0
                hybrid_alternate_starts = 0
                hybrid_oob_starts = 0
                maximum_model_difference = None
                for start_index, (epsilon, excited_scale) in enumerate(STARTS):
                    if init_valid:
                        fixed = current._initial_parameters(static, overlaps, epsilon, excited_scale)
                        pivoted, pivot_map = pivot_chart.encode_current_parameters(fixed)
                        hybrid_start, hybrid_map, details = hybrid_chart.encode_hybrid_chart(fixed)
                        fixed_oob = bool(np.any(fixed < lower) or np.any(fixed > upper))
                        hybrid_oob = bool(np.any(hybrid_start < lower) or np.any(hybrid_start > upper))
                        global_oob = bool(np.any(pivoted < lower) or np.any(pivoted > upper))
                        alt_count = int(details["alternate_pivot_count"])
                        model_difference = float(details["model_max_abs_difference"])
                        if model_difference > 2e-12:
                            raise ValueError("hybrid re-encoding changed the finite-Nt model")
                    else:
                        fixed_oob = hybrid_oob = global_oob = None
                        alt_count = None
                        model_difference = None
                    fixed_oob_starts += int(bool(fixed_oob))
                    hybrid_alternate_starts += int(bool(alt_count))
                    hybrid_oob_starts += int(bool(hybrid_oob))
                    maximum_model_difference = max(maximum_model_difference or 0.0,
                                                   model_difference or 0.0)
                    start_rows.append({
                        "panel_id": panel_id, "seed": seed, "relative_noise": noise,
                        "start_index": start_index, "epsilon_start": epsilon,
                        "excited_overlap_scale_start": excited_scale,
                        "initializer_target_operator0_abs": target_abs,
                        "initializer_floor_hit": target_floor,
                        "initializer_all_radii_valid": init_valid,
                        "fixed_out_of_bounds": fixed_oob,
                        "fixed_out_of_bounds_coordinate_count": (
                            int(np.count_nonzero(fixed < lower) + np.count_nonzero(fixed > upper))
                            if init_valid else None
                        ),
                        "global_pivot_out_of_bounds": global_oob,
                        "hybrid_alternate_pivot_count": alt_count,
                        "hybrid_out_of_bounds": hybrid_oob,
                        "hybrid_model_max_abs_difference": model_difference,
                    })
                panel_rows.append({
                    "panel_id": panel_id, "seed": seed, "relative_noise": noise,
                    "split_id": manifest["split_id"],
                    "raw_matrices_sha256": input_hashes["raw_matrices"],
                    "initializer_status": "VALID" if init_valid else "FAILED",
                    "initializer_target_operator0_abs": target_abs,
                    "initializer_floor_hit": target_floor,
                    "initializer_fits_planned": len(two_state.R_VALUES),
                    "initializer_fits_valid": sum(bool(row.get("success")) for row in receipts),
                    "initializer_max_condition_number": max(
                        (float(row["condition_number"]) for row in receipts
                         if row.get("condition_number") is not None), default=None,
                    ),
                    "fixed_out_of_bounds_starts": fixed_oob_starts if init_valid else None,
                    "hybrid_alternate_pivot_starts": hybrid_alternate_starts if init_valid else None,
                    "hybrid_out_of_bounds_starts": hybrid_oob_starts if init_valid else None,
                    "hybrid_model_max_abs_difference": maximum_model_difference,
                })
                completed_panels += 1
                for entry in snapshot.capture_entries.values():
                    if entry["status"] != "valid":
                        raise ValueError(f"source capture failed for {panel_id}")
                _write_csv(out / "source_capture.csv", capture_rows)
                _write_csv(out / "nt32_initializer_fits.csv", initializer_rows)
                _write_csv(out / "panel_activation.csv", panel_rows)
                _write_csv(out / "start_activation.csv", start_rows)
                status = json.loads(progress_status_path.read_text(encoding="utf-8"))
                status["completed_panels"] = completed_panels
                status["completed_initializer_fits"] = len(initializer_rows)
                _write_json(progress_status_path, status)
                with progress.open("a", encoding="utf-8") as stream:
                    stream.write(json.dumps({
                        "completed_panels": completed_panels,
                        "planned_panels": len(SEEDS) * len(NOISE_LEVELS),
                        "panel_id": panel_id, "initializer_status": panel_rows[-1]["initializer_status"],
                        "target_operator0_abs": target_abs,
                        "fixed_out_of_bounds_starts": panel_rows[-1]["fixed_out_of_bounds_starts"],
                        "hybrid_alternate_pivot_starts": panel_rows[-1]["hybrid_alternate_pivot_starts"],
                    }, sort_keys=True) + "\n")
    except Exception as exc:
        status = json.loads(progress_status_path.read_text(encoding="utf-8"))
        status.update({"status": "ABORTED_DURING_RUN", "error": f"{type(exc).__name__}: {exc}"})
        _write_json(progress_status_path, status)
        raise

    by_noise = {}
    for noise in NOISE_LEVELS:
        selected_panels = [row for row in panel_rows if row["relative_noise"] == noise]
        selected_starts = [row for row in start_rows if row["relative_noise"] == noise]
        floor_hits = sum(bool(row["initializer_floor_hit"]) for row in selected_panels)
        interval = _wilson_interval(floor_hits, len(selected_panels))
        by_noise[f"{noise:g}"] = {
            "panel_count": len(selected_panels),
            "initializer_planned": sum(row["initializer_fits_planned"] for row in selected_panels),
            "initializer_valid": sum(row["initializer_fits_valid"] for row in selected_panels),
            "initializer_floor_hits": floor_hits,
            "floor_hit_fraction": floor_hits / len(selected_panels),
            "floor_hit_fraction_wilson_95": list(interval),
            "median_target_operator0_abs": float(np.median([
                row["initializer_target_operator0_abs"] for row in selected_panels
                if row["initializer_target_operator0_abs"] is not None
            ])),
            "fixed_out_of_bounds": sum(bool(row["fixed_out_of_bounds"]) for row in selected_starts),
            "fixed_out_of_bounds_planned": len(selected_starts),
            "hybrid_alternate_pivot_starts": sum(bool(row["hybrid_alternate_pivot_count"]) for row in selected_starts),
            "hybrid_alternate_pivot_planned": len(selected_starts),
            "hybrid_out_of_bounds": sum(bool(row["hybrid_out_of_bounds"]) for row in selected_starts),
            "maximum_hybrid_model_difference": max(
                (float(row["hybrid_model_max_abs_difference"] or 0.0) for row in selected_panels),
                default=0.0,
            ),
        }
    summary = {
        "schema": "wilson-f-nt32-hybrid-activation-summary-v1",
        "status": "ACTIVATION_AUDIT_COMPLETE", "certified": False,
        "classification": "fresh exact-zero synthetic initializer/bounds activation audit; no full optimizer fits",
        "panel_denominator": {"planned": len(panel_rows), "valid": sum(row["initializer_status"] == "VALID" for row in panel_rows),
                              "failed": sum(row["initializer_status"] != "VALID" for row in panel_rows), "abstained": 0},
        "initializer_denominator": {"planned": len(initializer_rows), "valid": sum(row["status"] == "VALID" for row in initializer_rows),
                                    "failed": sum(row["status"] != "VALID" for row in initializer_rows), "abstained": 0},
        "source_capture_denominator": {"planned": len(capture_rows),
                                       "valid": sum(row["status"] == "valid" for row in capture_rows),
                                       "failed": sum(row["status"] == "failed" for row in capture_rows),
                                       "abstained": sum(row["status"] == "abstained" for row in capture_rows)},
        "start_denominator": {"planned": len(start_rows), "fixed_out_of_bounds": sum(bool(row["fixed_out_of_bounds"]) for row in start_rows),
                              "hybrid_alternate_pivot": sum(bool(row["hybrid_alternate_pivot_count"]) for row in start_rows),
                              "hybrid_out_of_bounds": sum(bool(row["hybrid_out_of_bounds"]) for row in start_rows)},
        "by_noise": by_noise,
        "scope_limits": ["12 seeds per noise level", "Monte Carlo interval is descriptive and is not physical coverage",
                         "no full fits, profile intervals, force errors, production inputs, sealed data, GPU or QUDA"],
        "physical_score": None,
    }
    _write_json(out / "dgp_design.json", {
        "truth": multireplicate.exact_zero._generate_matrices(SEEDS[0])[1],
        "seed_ids": list(SEEDS), "noise_levels": list(NOISE_LEVELS),
        "panel_raw_matrices_sha256": {row["panel_id"]: row["raw_matrices_sha256"] for row in panel_rows},
        "truth_used_for_initialization": False,
    })
    _write_json(out / "summary.json", summary)
    _write_csv(out / "source_capture.csv", capture_rows)
    _write_csv(out / "nt32_initializer_fits.csv", initializer_rows)
    _write_csv(out / "panel_activation.csv", panel_rows)
    _write_csv(out / "start_activation.csv", start_rows)
    _plot(out / "hybrid_activation.png", panel_rows, start_rows, by_noise)
    _write_readme(out / "README.md", summary)
    source_paths = {
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_activation_screen.py": Path(__file__),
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
    _write_json(out / "source_hashes.json", {name: _sha_file(path) for name, path in source_paths.items()})
    artifacts = [path for path in out.rglob("*") if path.is_file()
                 and path.name not in {"artifact_hashes.json", "execution_status.json"}]
    _write_json(out / "artifact_hashes.json", {
        path.relative_to(out).as_posix(): _sha_file(path) for path in sorted(artifacts)
    })
    status = json.loads(progress_status_path.read_text(encoding="utf-8"))
    status.update({"status": "COMPLETE", "error": None})
    _write_json(progress_status_path, status)
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--finalize-existing", action="store_true",
                        help="rebuild plot/report/hash receipts from an existing completed CSV/JSON output")
    args = parser.parse_args(argv)
    result = finalize_existing(args.output) if args.finalize_existing else build(args.output)
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
