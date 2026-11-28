"""Fresh synthetic boundary/control screen for three Wilson phase charts."""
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
from scipy.linalg import cholesky

from tasks.wilson_loop import f_lane_absolute_force_bootstrap_diagnostic as snapshot_writer
from tasks.wilson_loop import f_lane_pivot_chart_exact_zero_screen as exact_zero
from tasks.wilson_loop import f_lane_pivot_chart_fit_comparison as fit_comparison
from tasks.wilson_loop import f_lane_pivot_chart_nt32_hybrid_screen as hybrid_chart
from tasks.wilson_loop import f_lane_pivot_chart_nt32_initializer_screen as initializer_screen
from tasks.wilson_loop import f_lane_three_static_pivot_chart as pivot_chart
from tasks.wilson_loop import f_lane_three_static_two_vacuum_candidate as current
from tasks.wilson_loop import f_lane_two_sector_fit_candidate as two_state
from tasks.wilson_loop import f_lane_two_sector_omitted_coverage_diagnostic as noise_source


TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "f_lane_pivot_chart_nt32_hybrid_fresh_20261128_v1"
STRATA = {"exact_zero_boundary": 0.0, "safe_op0_control": 0.05}
SEEDS = (202611281501, 202611281502, 202611281503)
RELATIVE_NOISE = 0.003
N_BLOCKS = 96
AR1_RHO = 0.5
MAX_NFEV = 2000
TOLERANCE = 1e-10
STARTS = initializer_screen.STARTS
METHODS = ("fixed_operator0", "largest_component_pivot", "adaptive_hybrid")
LABELS = {
    "fixed_operator0": "fixed op0",
    "largest_component_pivot": "global largest pivot",
    "adaptive_hybrid": "per-transition hybrid",
}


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


def _dgp_truth(stratum: str) -> tuple[np.ndarray, np.ndarray, float]:
    if stratum not in STRATA:
        raise ValueError(f"unknown frozen DGP stratum: {stratum}")
    static, overlaps, epsilon = exact_zero._truth()
    overlaps = overlaps.copy()
    overlaps[exact_zero.ZERO_TRANSITION][0] = STRATA[stratum] + 0.0j
    return static, overlaps, epsilon


def _mean_matrices(stratum: str) -> np.ndarray:
    static, overlaps, epsilon = _dgp_truth(stratum)
    vacuum = np.asarray((0.0, epsilon), dtype=np.float64)
    means = np.empty(
        (len(two_state.NT_VALUES), len(two_state.R_VALUES),
         len(two_state.T_VALUES), 3, 3), dtype=np.complex128,
    )
    for ri in range(len(two_state.R_VALUES)):
        for nti, nt in enumerate(two_state.NT_VALUES):
            partition = float(np.sum(np.exp(-vacuum * nt)))
            for ti, time_extent in enumerate(two_state.T_VALUES):
                weights = np.exp(
                    -vacuum[:, None] * (nt - time_extent)
                    -static[ri][None, :] * time_extent
                ) / partition
                means[nti, ri, ti] = np.einsum(
                    "mn,mni,mnj->ij", weights, overlaps[ri],
                    overlaps[ri].conj(), optimize=True,
                )
    return means


def _generate_panel(stratum: str, seed: int) -> tuple[np.ndarray, dict[str, Any]]:
    """Generate one fresh 96-block panel using the frozen positive-spectrum toy."""
    static, overlaps, epsilon = _dgp_truth(stratum)
    means = _mean_matrices(stratum)
    rng = np.random.default_rng(seed)
    matrices = np.empty(
        (N_BLOCKS, len(two_state.NT_VALUES), len(two_state.R_VALUES),
         len(two_state.T_VALUES), 3, 3), dtype=np.complex128,
    )
    rho_scale = math.sqrt(1.0 - AR1_RHO ** 2)
    for nti in range(len(two_state.NT_VALUES)):
        for ri in range(len(two_state.R_VALUES)):
            for ti in range(len(two_state.T_VALUES)):
                mean = means[nti, ri, ti]
                sigma = max(float(np.max(np.abs(mean))) * RELATIVE_NOISE, 1e-9)
                innovations = np.stack([
                    noise_source._hermitian_noise(rng) for _ in range(N_BLOCKS)
                ])
                sequence = np.empty_like(innovations)
                sequence[0] = innovations[0]
                for block in range(1, N_BLOCKS):
                    sequence[block] = (
                        AR1_RHO * sequence[block - 1] + rho_scale * innovations[block]
                    )
                matrices[:, nti, ri, ti] = mean + sigma * sequence
    protocol = {
        "stratum": stratum, "seed": int(seed), "n_blocks": N_BLOCKS,
        "ar1_rho": AR1_RHO, "relative_noise": RELATIVE_NOISE,
        "target_operator0_overlap": float(overlaps[exact_zero.ZERO_TRANSITION][0].real),
        "target_transition": {
            "R": two_state.R_VALUES[exact_zero.ZERO_TRANSITION[0]],
            "vacuum_state_m": exact_zero.ZERO_TRANSITION[1],
            "static_state_n": exact_zero.ZERO_TRANSITION[2], "operator_index": 0,
        },
        "truth_absolute_force_lattice_units": float(static[1, 0] - static[0, 0]),
        "truth_used_for_fit_initialization": False,
    }
    return matrices, protocol


def _count(rows: list[dict[str, Any]]) -> dict[str, int]:
    valid = sum(bool(row["valid"]) for row in rows)
    abstained = sum(str(row["status"]).startswith("ABSTAIN") for row in rows)
    return {"planned": len(rows), "valid": valid,
            "failed": len(rows) - valid - abstained, "abstained": abstained}


def _plot(path: Path, panel_rows: list[dict[str, Any]], fit_rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.9))
    methods = list(METHODS)
    colors = ["#3978a8", "#d07a2d", "#4a9b69"]
    x = np.arange(len(STRATA))
    width = 0.24
    for mi, (method, color) in enumerate(zip(methods, colors)):
        rates = []
        for stratum in STRATA:
            planned = [row for row in fit_rows
                       if row["stratum"] == stratum and row["method"] == method]
            rates.append(sum(bool(row["valid"]) for row in planned) / len(planned))
        axes[0].bar(x + (mi - 1) * width, rates, width, color=color,
                    label=LABELS[method])
    axes[0].set_xticks(x, ["exact-zero boundary", "safe op0 control"])
    axes[0].set_ylim(0, 1.05)
    axes[0].set_ylabel("valid fits / 9 planned")
    axes[0].set_title("Full-fit completion by stratum")
    axes[0].legend(frameon=False, fontsize=7)

    for si, stratum in enumerate(STRATA):
        selected = [row for row in panel_rows if row["stratum"] == stratum]
        axes[1].scatter(
            [si + (SEEDS.index(int(row["seed"])) - 1) * 0.055 for row in selected],
            [row["initializer_target_operator0_abs"] for row in selected],
            color="#643a8d" if si == 0 else "#277a6a", s=32,
            label="boundary" if si == 0 else "control",
        )
    axes[1].axhline(float(np.exp(-12.0)), color="#333333", linestyle="--",
                    label=r"fixed-fit floor $e^{-12}$")
    axes[1].set_yscale("log")
    axes[1].set_xticks(x, ["exact-zero boundary", "safe op0 control"])
    axes[1].set_ylabel(r"initialized $|Z_0|$ at target transition")
    axes[1].set_title(r"$N_t=32$ start vs fixed-chart bound")
    axes[1].legend(frameon=False, fontsize=7)

    for mi, (method, color) in enumerate(zip(methods, colors)):
        values, centers = [], []
        for si, stratum in enumerate(STRATA):
            for panel_i, seed in enumerate(SEEDS):
                group = [row["force_error"] for row in fit_rows
                         if row["stratum"] == stratum and row["seed"] == seed
                         and row["method"] == method and row["valid"]
                         and row["force_error"] is not None]
                if group:
                    values.append(float(np.mean(group)))
                    centers.append(si + (mi - 1) * 0.07 + (panel_i - 1) * 0.012)
        if values:
            axes[2].scatter(centers, values, color=color, marker="o", s=26,
                            label=LABELS[method])
    axes[2].set_yscale("log")
    axes[2].set_xticks(x, ["exact-zero boundary", "safe op0 control"])
    axes[2].set_ylabel("panel mean absolute point error (lattice units)")
    axes[2].set_title("Only valid starts; one dot per panel")
    axes[2].legend(frameon=False, fontsize=7)
    fig.suptitle("Fresh synthetic phase-chart screen; 3 seeds per stratum")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def _write_readme(path: Path, summary: dict[str, Any]) -> None:
    rows = [
        "# Fresh matched-Nt32 hybrid chart boundary/control screen",
        "",
        "**Classification:** six newly generated open synthetic panels; small numerical method screen, not physical calibration or interval coverage.",
        "",
        "![Boundary/control chart comparison](hybrid_fresh_comparison.png)",
        "",
        "## Frozen data flow",
        "",
        "`protocol and gate frozen -> generate 3 new RNG-seed panels in each of two truth strata -> hash/capture raw matrices, manifest and lane contract -> fit each panel's Nt=32 3-state initializer -> build paired fixed/global-pivot/per-transition-hybrid starts -> run identical full finite-Nt fits -> report every planned outcome and panel-level point error`.",
        "",
        "The boundary stratum has exact truth `Z_0(R=2,m=0,n=2)=0`; the control sets only that truth component to `0.05`, safely above the full-fit `exp(-12)` coordinate floor. Both strata use the same other spectrum and overlaps, `N_t={16,32}`, `T=3…7`, 96 ordered blocks, AR(1) `rho=0.5`, and relative matrix noise `0.003`. Seed IDs are paired across strata, with fresh deterministic RNG streams. The matched-`N_t=32` initializer sees only its panel blocks; exact truth is used only for final force-point error.",
        "",
        "The chart rules, three starts, full-fit objective, covariance estimator, bounds, solver and validity rule were frozen in `protocol.json` before panel generation. Hybrid keeps op0 when initializer `log|Z_0| >= -12`; otherwise it chooses the largest-magnitude component and keeps that pivot fixed during the optimizer call. The advance rule requires hybrid to be no worse than global pivot in completion and median valid-fit force error in **each** stratum, with no higher max-evaluation failure count.",
        "",
        "| Stratum | Chart | Planned | Valid | Failed | Abstained | Median valid-fit force error |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for stratum, by_method in summary["stratum_results"].items():
        for method in METHODS:
            count = by_method[method]["counts"]
            error = by_method[method]["median_valid_force_error_lattice_units"]
            error_text = "n/a" if error is None else f"{error:.6g}"
            rows.append(
                f"| {stratum} | {LABELS[method]} | {count['planned']} | {count['valid']} | {count['failed']} | {count['abstained']} | {error_text} |"
            )
    rows += [
        "",
        f"Advance-gate decision: **{summary['predeclared_advance_gate']['status']}**. The decision is an exploratory method-development rule on three synthetic replicates per stratum; it is not a statistical guarantee or a claim about physical data. Local rank 67/67 is not sufficient evidence of global identification. See `panel_summary.csv` and `fit_results.csv` for per-panel initializer values, complete planned denominators, status, rank, condition number, force errors, and solver cap outcomes.",
        "",
        "This screen is deliberately small and reuses the same toy model family as prior method development while drawing fresh seeds and a distinct op0-safe control truth. It does not establish profile coverage, a physical overlap floor, estimator bias/variance, production conventions, q/h/x contamination bounds, or an absolute force uncertainty. No production or sealed input, GPU or QUDA was used. C finite-`T` Creutz and F ground-state static force remain separate and uncertified; both lanes are `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`.",
        "",
    ]
    path.write_text("\n".join(rows), encoding="utf-8")


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    fit_comparison.MAX_NFEV = MAX_NFEV
    protocol = {
        "schema": "wilson-f-nt32-hybrid-fresh-boundary-control-v1",
        "classification": "fresh synthetic chart feasibility screen; not coverage calibration",
        "strata_target_op0_truth": STRATA, "seeds_per_stratum": list(SEEDS),
        "relative_noise": RELATIVE_NOISE, "blocks_per_panel": N_BLOCKS,
        "within_panel_ordered_block_rho": AR1_RHO,
        "paired_seed_rule": "same seed IDs across strata; each stratum uses a deterministic independent NumPy RNG stream initialized by the listed seed",
        "panel_axes": {"Nt": list(two_state.NT_VALUES), "R": list(two_state.R_VALUES),
                       "T": list(two_state.T_VALUES), "operator_count": 3},
        "initializer": "fit three static states at Nt=32 separately by R using only the panel block matrices",
        "charts": {
            "fixed_operator0": "op0 is positive real for every transition vector",
            "largest_component_pivot": "largest-magnitude operator selected for every transition vector",
            "adaptive_hybrid": "keep op0 when log|Z0| >= -12; otherwise choose the largest-magnitude component; pivot map held fixed during each fit",
        },
        "starts_epsilon_excited_scale": [list(row) for row in STARTS],
        "solver": f"TRF analytic chart Jacobian, x_scale=jac, max_nfev={MAX_NFEV}, ftol=xtol=gtol={TOLERANCE}",
        "validity": "solver success, finite fit, local Jacobian rank 67/67; initial coordinates must satisfy the unchanged shared bounds",
        "predeclared_advance_gate": "hybrid must be no worse than global pivot in full-fit valid count and median absolute force-point error among valid fits in each stratum; hybrid may not have a higher max-evaluation failure count in either stratum",
        "not_claimed": ["finite-sample interval coverage", "physical overlap identifiability", "production initializer performance", "global chart ranking", "physical score"],
        "physical_score": None, "certified": False,
    }
    _write_json(out / "protocol.json", protocol)
    contract_bytes = (TASK_DIR / "lane_contract_v2.json").read_bytes()
    _write_json(out / "execution_status.json", {
        "schema": "wilson-f-nt32-hybrid-fresh-execution-v1", "status": "RUNNING",
        "planned_panels": len(STRATA) * len(SEEDS), "completed_panels": 0,
        "planned_fits": len(STRATA) * len(SEEDS) * len(STARTS) * len(METHODS),
        "completed_fits": 0, "error": None,
    })
    progress_path = out / "execution_progress.jsonl"
    progress_path.write_text("", encoding="utf-8")
    capture_rows: list[dict[str, Any]] = []
    init_rows: list[dict[str, Any]] = []
    fit_rows: list[dict[str, Any]] = []
    panel_rows: list[dict[str, Any]] = []
    dgp_rows: dict[str, Any] = {}
    expected_fit_count = len(STRATA) * len(SEEDS) * len(STARTS) * len(METHODS)
    truth_force = float(exact_zero._generate_matrices(SEEDS[0])[1]["truth_absolute_force_lattice_units"])
    status_path = out / "execution_status.json"

    try:
        panel_index = 0
        for stratum, target_op0 in STRATA.items():
            dgp_rows[stratum] = {"target_operator0_truth": target_op0, "panels": {}}
            for seed in SEEDS:
                panel_id = f"{stratum}_seed_{seed}"
                matrices, dgp = _generate_panel(stratum, seed)
                panel_dir = out / "source_package" / panel_id
                snapshot, hashes = snapshot_writer._snapshot_from_matrices(
                    panel_dir, matrices, contract_bytes,
                    f"F-synthetic-open-hybrid-fresh-{stratum}-{seed}",
                )
                manifest, captured_matrices = two_state._validate_raw_snapshot(
                    snapshot, manifest_name="manifest", matrix_name="raw_matrices",
                    contract_name="lane_contract",
                )
                if not np.array_equal(matrices, captured_matrices):
                    raise ValueError(f"byte-captured matrices differ from generated panel {panel_id}")
                capture_rows.extend({
                    "panel_id": panel_id, "source_name": name,
                    "status": entry["status"],
                    "expected_sha256": entry["expected_sha256"],
                    "observed_sha256": entry["observed_sha256"],
                } for name, entry in snapshot.capture_entries.items())
                dgp_rows[stratum]["panels"][panel_id] = {
                    **dgp, "split_id": manifest["split_id"],
                    "raw_matrices_sha256": hashes["raw_matrices"],
                }
                static_guesses, overlap_guesses, init_receipts = initializer_screen._fit_nt32_initializer(
                    captured_matrices,
                )
                init_rows.extend({"stratum": stratum, "panel_id": panel_id,
                                  "seed": seed, **receipt} for receipt in init_receipts)
                init_valid = static_guesses is not None and overlap_guesses is not None
                target_init = float(abs(overlap_guesses[0][2, 0])) if init_valid else None
                blocks = two_state._observed_vectors(captured_matrices)
                mean = blocks.mean(axis=0)
                covariance, covariance_diag = two_state._regularized_mean_covariance(blocks)
                covariance_cholesky = cholesky(covariance, lower=True, check_finite=True)
                lower, upper = fit_comparison._bounds()
                panel_fit_rows: list[dict[str, Any]] = []
                for start_index, (epsilon, excited_scale) in enumerate(STARTS):
                    if init_valid:
                        fixed = current._initial_parameters(
                            static_guesses, overlap_guesses, epsilon, excited_scale,
                        )
                        global_pivot, global_map = pivot_chart.encode_current_parameters(fixed)
                        hybrid_start, hybrid_map, hybrid_details = hybrid_chart.encode_hybrid_chart(fixed)
                        if max(hybrid_details["model_max_abs_difference"], float(np.max(np.abs(
                            current._model_vectors(fixed)
                            - pivot_chart.model_vectors(global_pivot, global_map)
                        )))) > 2e-12:
                            raise ValueError("one of the chart starts changed the positive-spectrum model")
                        initial_by_method = {
                            "fixed_operator0": (fixed, None),
                            "largest_component_pivot": (global_pivot, global_map),
                            "adaptive_hybrid": (hybrid_start, hybrid_map),
                        }
                    else:
                        initial_by_method = {method: (None, None) for method in METHODS}
                    for method in METHODS:
                        initial, pivot_map = initial_by_method[method]
                        if initial is None:
                            result = fit_comparison._start_abstention(
                                "ABSTAIN_NT32_INITIALIZER_FAILED", "one or more per-R initializer fits failed",
                            )
                        else:
                            result = fit_comparison._run_one(
                                method, initial, pivot_map, mean, covariance_cholesky,
                                lower, upper,
                            )
                        force = result.get("force")
                        row = {
                            "stratum": stratum, "panel_id": panel_id,
                            "panel_index": panel_index, "seed": seed,
                            "relative_noise": RELATIVE_NOISE,
                            "start_index": start_index, "epsilon_start": epsilon,
                            "excited_overlap_scale_start": excited_scale,
                            "method": method,
                            "initializer_target_operator0_abs": target_init,
                            "truth_target_operator0_abs": target_op0,
                            "truth_absolute_force_lattice_units": truth_force,
                            "force_error": abs(float(force) - truth_force)
                            if force is not None else None,
                            "initializer_all_radii_valid": init_valid,
                            "hybrid_pivot_switch_count": (
                                hybrid_details["alternate_pivot_count"] if init_valid else None
                            ),
                            **result,
                        }
                        fit_rows.append(row)
                        panel_fit_rows.append(row)
                        with progress_path.open("a", encoding="utf-8") as stream:
                            stream.write(json.dumps({
                                "completed_fits": len(fit_rows),
                                "planned_fits": expected_fit_count,
                                "panel_id": panel_id, "start_index": start_index,
                                "method": method, "status": result["status"],
                                "valid": bool(result["valid"]),
                            }, sort_keys=True) + "\n")
                for method in METHODS:
                    chosen = [row for row in panel_fit_rows if row["method"] == method]
                    panel_rows.append({
                        "stratum": stratum, "panel_id": panel_id, "seed": seed,
                        "split_id": manifest["split_id"],
                        "initializer_target_operator0_abs": target_init,
                        "initializer_valid_radii": sum(bool(row.get("success")) for row in init_receipts),
                        "initializer_planned_radii": len(two_state.R_VALUES),
                        "method": method, **_count(chosen),
                        "median_valid_force_error_lattice_units": (
                            float(np.median([row["force_error"] for row in chosen
                                             if row["valid"] and row["force_error"] is not None]))
                            if any(row["valid"] and row["force_error"] is not None for row in chosen)
                            else None
                        ),
                        "max_nfev_failure_count": sum(
                            not row["valid"] and int(row.get("nfev") or 0) >= MAX_NFEV
                            for row in chosen
                        ),
                        "covariance_condition_number": covariance_diag["condition_number"],
                    })
                panel_index += 1
                status = json.loads(status_path.read_text(encoding="utf-8"))
                status["completed_panels"] = panel_index
                status["completed_fits"] = len(fit_rows)
                _write_json(status_path, status)
                _write_csv(out / "source_capture.csv", capture_rows)
                _write_csv(out / "nt32_initializer_fits.csv", init_rows)
                _write_csv(out / "fit_results.csv", fit_rows)
                _write_csv(out / "panel_summary.csv", panel_rows)
    except Exception as exc:
        status = json.loads(status_path.read_text(encoding="utf-8"))
        status.update({"status": "ABORTED_DURING_RUN", "error": f"{type(exc).__name__}: {exc}",
                       "completed_fits": len(fit_rows)})
        _write_json(status_path, status)
        raise

    _write_json(out / "dgp_design.json", {
        "seed_ids": list(SEEDS), "strata": dgp_rows,
        "panel_matrix_sha256": {
            panel_id: info["raw_matrices_sha256"]
            for group in dgp_rows.values() for panel_id, info in group["panels"].items()
        },
        "truth_used_for_initialization": False,
        "truth_used_for_force_error_only": True,
    })
    stratum_results = {}
    for stratum in STRATA:
        by_method = {}
        for method in METHODS:
            selected = [row for row in fit_rows if row["stratum"] == stratum and row["method"] == method]
            errors = [row["force_error"] for row in selected
                      if row["valid"] and row["force_error"] is not None]
            by_method[method] = {
                "counts": _count(selected),
                "median_valid_force_error_lattice_units": float(np.median(errors)) if errors else None,
                "max_nfev_failure_count": sum(
                    not row["valid"] and int(row.get("nfev") or 0) >= MAX_NFEV
                    for row in selected
                ),
            }
        stratum_results[stratum] = by_method
    gate_reasons = []
    for stratum, by_method in stratum_results.items():
        hybrid_counts = by_method["adaptive_hybrid"]["counts"]
        pivot_counts = by_method["largest_component_pivot"]["counts"]
        if hybrid_counts["valid"] < pivot_counts["valid"]:
            gate_reasons.append(f"{stratum}: hybrid completion below global pivot")
        hybrid_error = by_method["adaptive_hybrid"]["median_valid_force_error_lattice_units"]
        pivot_error = by_method["largest_component_pivot"]["median_valid_force_error_lattice_units"]
        if hybrid_error is None or pivot_error is None or hybrid_error > pivot_error:
            gate_reasons.append(f"{stratum}: hybrid median valid-fit force error not no-worse")
        if (by_method["adaptive_hybrid"]["max_nfev_failure_count"]
                > by_method["largest_component_pivot"]["max_nfev_failure_count"]):
            gate_reasons.append(f"{stratum}: hybrid max-evaluation failure count exceeds pivot failures")
    summary = {
        "schema": "wilson-f-nt32-hybrid-fresh-summary-v1",
        "status": "FRESH_SYNTHETIC_SCREEN_COMPLETE", "certified": False,
        "classification": "fresh synthetic boundary/control chart feasibility screen",
        "panel_denominator": {"planned": len(STRATA) * len(SEEDS), "valid": panel_index,
                              "failed": 0, "abstained": 0},
        "source_capture_denominator": {
            "planned": len(capture_rows), "valid": sum(row["status"] == "valid" for row in capture_rows),
            "failed": sum(row["status"] == "failed" for row in capture_rows),
            "abstained": sum(row["status"] == "abstained" for row in capture_rows),
        },
        "initializer_denominator": {
            "planned": len(init_rows), "valid": sum(row["status"] == "VALID" for row in init_rows),
            "failed": sum(row["status"] != "VALID" for row in init_rows),
        },
        "fit_denominators_by_method": {method: _count([row for row in fit_rows if row["method"] == method])
                                       for method in METHODS},
        "stratum_results": stratum_results,
        "predeclared_advance_gate": {
            "status": "PASS_EXPLORATORY_SCREEN" if not gate_reasons else "FAIL_NO_PRIMARY_PROMOTION",
            "reasons": gate_reasons,
        },
        "scope_limits": [
            "three synthetic seeds per stratum; no calibrated estimator inference",
            "fresh RNG seeds are independent simulation draws within the declared toy generator, not independent physical measurements",
            "no profile coverage, production conventions, contamination bounds or physical score",
            "no production/sealed data, GPU or QUDA",
        ],
        "physical_score": None,
    }
    _write_json(out / "summary.json", summary)
    _write_csv(out / "source_capture.csv", capture_rows)
    _write_csv(out / "nt32_initializer_fits.csv", init_rows)
    _write_csv(out / "fit_results.csv", fit_rows)
    _write_csv(out / "panel_summary.csv", panel_rows)
    _plot(out / "hybrid_fresh_comparison.png", panel_rows, fit_rows)
    _write_readme(out / "README.md", summary)
    source_paths = {
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_fresh_screen.py": Path(__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_screen.py": Path(hybrid_chart.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_initializer_screen.py": Path(initializer_screen.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_fit_comparison.py": Path(fit_comparison.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_exact_zero_screen.py": Path(exact_zero.__file__),
        "tasks/wilson_loop/f_lane_three_static_pivot_chart.py": Path(pivot_chart.__file__),
        "tasks/wilson_loop/f_lane_three_static_two_vacuum_candidate.py": Path(current.__file__),
        "tasks/wilson_loop/f_lane_two_sector_fit_candidate.py": Path(two_state.__file__),
        "tasks/wilson_loop/f_lane_absolute_force_bootstrap_diagnostic.py": Path(snapshot_writer.__file__),
        "tasks/wilson_loop/f_lane_two_sector_omitted_coverage_diagnostic.py": Path(noise_source.__file__),
        "tasks/wilson_loop/lane_contract_v2.json": TASK_DIR / "lane_contract_v2.json",
        "core/source_integrity.py": REPO_ROOT / "core/source_integrity.py",
        "core/npz_safety.py": REPO_ROOT / "core/npz_safety.py",
    }
    _write_json(out / "source_hashes.json", {name: _sha_file(path) for name, path in source_paths.items()})
    artifact_paths = [
        path for path in out.rglob("*") if path.is_file()
        and path.name not in {"artifact_hashes.json", "execution_status.json"}
    ]
    _write_json(out / "artifact_hashes.json", {
        path.relative_to(out).as_posix(): _sha_file(path) for path in sorted(artifact_paths)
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
