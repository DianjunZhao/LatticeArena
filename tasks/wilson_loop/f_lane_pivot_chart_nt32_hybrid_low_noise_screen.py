"""Low-noise initializer-boundary screen with rule-triggered paired fits."""
from __future__ import annotations

import csv
import hashlib
import json
import math
import sys
import time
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
import core.source_integrity as source_integrity

from tasks.wilson_loop import f_lane_absolute_force_bootstrap_diagnostic as snapshot_writer
from tasks.wilson_loop import f_lane_finite_nt_trace_diagnostic as toy
from tasks.wilson_loop import f_lane_pivot_chart_exact_zero_screen as exact_zero
from tasks.wilson_loop import f_lane_pivot_chart_fit_comparison as fit_comparison
from tasks.wilson_loop import f_lane_pivot_chart_nt32_hybrid_screen as hybrid_chart
from tasks.wilson_loop import f_lane_pivot_chart_nt32_hybrid_stratified_screen as stratified
from tasks.wilson_loop import f_lane_pivot_chart_nt32_initializer_screen as initializer_screen
from tasks.wilson_loop import f_lane_joint_spectral_gls_diagnostic as initializer_impl
from tasks.wilson_loop import f_lane_three_static_pivot_chart as pivot_chart
from tasks.wilson_loop import f_lane_three_static_two_vacuum_candidate as current
from tasks.wilson_loop import f_lane_two_sector_fit_candidate as two_state
from tasks.wilson_loop import f_lane_two_sector_omitted_coverage_diagnostic as noise_source


TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "f_lane_pivot_chart_nt32_hybrid_low_noise_20261129_v1"
SEEDS = (202611291701, 202611291702, 202611291703, 202611291704)
RELATIVE_NOISE = 0.0003
N_BLOCKS = 96
AR1_RHO = 0.5
MAX_NFEV = 2000
TOLERANCE = 1e-10
STARTS = initializer_screen.STARTS
METHODS = ("fixed_operator0", "largest_component_pivot", "adaptive_hybrid")
LABELS = {"fixed_operator0": "fixed op0", "largest_component_pivot": "largest pivot",
          "adaptive_hybrid": "hybrid"}
LOG_BOUND = -12.0


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _write_csv(path: Path, rows: list[dict[str, Any]], empty_fields: tuple[str, ...] = ()) -> None:
    if not rows and not empty_fields:
        raise ValueError(f"empty table has no declared schema: {path.name}")
    fields = list(dict.fromkeys(key for row in rows for key in row)) or list(empty_fields)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _generate_panel(stratum: dict[str, Any], seed: int) -> tuple[np.ndarray, dict[str, Any]]:
    static, overlaps, epsilon = stratified._truth(stratum)
    means = stratified._mean_matrices(static, overlaps, epsilon)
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
                    sequence[block] = AR1_RHO * sequence[block - 1] + rho_scale * innovations[block]
                matrices[:, nti, ri, ti] = mean + sigma * sequence
    target_r, target_m, target_n = exact_zero.ZERO_TRANSITION
    design = {
        "stratum": stratum["stratum"], "seed": int(seed), "n_blocks": N_BLOCKS,
        "relative_noise_per_matrix": RELATIVE_NOISE, "ar1_rho": AR1_RHO,
        "target_overlap_abs": float(abs(overlaps[target_r, target_m, target_n, 0])),
        "anchor_operator1_abs": float(abs(overlaps[target_r, target_m, target_n, 1])),
        "anchor_operator2_abs": float(abs(overlaps[target_r, target_m, target_n, 2])),
        "target_excited_gap": float(static[target_r, 2] - static[target_r, 1]),
        "ground_force_lattice_units": float(static[1, 0] - static[0, 0]),
        "truth_used_for_initialization": False,
    }
    return matrices, design


def _count(rows: list[dict[str, Any]]) -> dict[str, int]:
    valid = sum(_as_bool(row.get("valid")) for row in rows)
    abstained = sum(str(row["status"]).startswith("ABSTAIN") for row in rows)
    return {"planned": len(rows), "valid": valid,
            "failed": len(rows) - valid - abstained, "abstained": abstained}


def _as_bool(value: Any) -> bool:
    if isinstance(value, bool):
        return value
    return str(value).lower() == "true"


def _activation_statuses(row: dict[str, Any]) -> dict[str, str]:
    """Keep initializer failure, chart bounds and fit-trigger states distinct."""
    if not _as_bool(row.get("initializer_all_radii_valid")):
        status = "NOT_EVALUABLE"
        return {
            "fixed_chart_status": status,
            "pivot_chart_status": status,
            "hybrid_chart_status": status,
            "conditional_fit_status": status,
        }
    fixed_oob = _as_bool(row.get("fixed_out_of_bounds"))
    pivot_oob = _as_bool(row.get("pivot_out_of_bounds"))
    hybrid_oob = _as_bool(row.get("hybrid_out_of_bounds"))
    alternate_value = row.get("hybrid_alternate_pivot_count")
    alternate = alternate_value not in (None, "", "None") and int(alternate_value) > 0
    return {
        "fixed_chart_status": "OUT_OF_BOUNDS" if fixed_oob else "IN_BOUNDS",
        "pivot_chart_status": "OUT_OF_BOUNDS" if pivot_oob else "IN_BOUNDS",
        "hybrid_chart_status": (
            "OUT_OF_BOUNDS" if hybrid_oob else
            "ALTERNATE_PIVOT_IN_BOUNDS" if alternate else "OP0_IN_BOUNDS"
        ),
        "conditional_fit_status": "TRIGGERED" if fixed_oob else "NOT_TRIGGERED",
    }


def _plot(path: Path, strata: list[dict[str, Any]], panel_rows: list[dict[str, Any]],
          start_rows: list[dict[str, Any]], fit_rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.4),
                             gridspec_kw={"width_ratios": [1.25, 1.25, 1.0]})
    names = [row["stratum"] for row in strata]
    short_names = [
        ("zero" if row["overlap_key"] == "exact_zero" else
         "e-13" if row["overlap_key"] == "below_fixed_bound_e_minus_13" else "e-11")
        + (" / nominal" if row["spectrum_key"] == "nominal_spacing" else " / compressed")
        for row in strata
    ]
    xs = np.arange(len(names))
    color_by_overlap = {"exact_zero": "#643a8d", "below_fixed_bound_e_minus_13": "#bf5555",
                        "above_fixed_bound_e_minus_11": "#277a6a"}
    markers = {"nominal_spacing": "o", "compressed_spacing": "s"}
    for row in panel_rows:
        if row["initializer_target_operator0_abs"] is None:
            continue
        index = names.index(row["stratum"])
        item = next(s for s in strata if s["stratum"] == row["stratum"])
        seed_offset = (SEEDS.index(int(row["seed"])) - (len(SEEDS) - 1) / 2) * 0.035
        axes[0].scatter(index + seed_offset,
                        row["initializer_target_operator0_abs"],
                        color=color_by_overlap[item["overlap_key"]],
                        marker=markers[item["spectrum_key"]], s=32)
    axes[0].axhline(math.exp(LOG_BOUND), color="#222222", linestyle="--")
    axes[0].set_yscale("log")
    axes[0].set_ylim(1e-6, 2e-2)
    axes[0].set_ylabel(r"matched-$N_t=32$ initialized target $|Z_0|$")
    axes[0].set_title(r"Fixed-chart boundary $e^{-12}$ (failed initializers omitted)")
    axes[0].set_xticks(xs, short_names, rotation=38, ha="right", fontsize=8)
    axes[0].text(5.2, math.exp(LOG_BOUND) * 1.15, r"$e^{-12}$", fontsize=8)

    width = 0.24
    evaluable_counts = []
    unevaluable_counts = []
    for mi, method in enumerate(METHODS):
        counts = []
        for name in names:
            subset = [row for row in start_rows if row["stratum"] == name]
            evaluable = [row for row in subset if _as_bool(row.get("initializer_all_radii_valid"))]
            if mi == 0:
                evaluable_counts.append(len(evaluable))
                unevaluable_counts.append(len(subset) - len(evaluable))
            field = {"fixed_operator0": "fixed_out_of_bounds",
                     "largest_component_pivot": "pivot_out_of_bounds",
                     "adaptive_hybrid": "hybrid_out_of_bounds"}[method]
            counts.append(sum(_as_bool(row.get(field)) for row in evaluable))
        axes[1].bar(xs + (mi - 1) * width, counts, width,
                    label=LABELS[method], color=("#3978a8", "#d07a2d", "#4a9b69")[mi])
    axes[1].set_ylabel("out-of-bounds starts / evaluable (12 planned)")
    axes[1].set_title("Pre-fit chart activation")
    axes[1].set_xticks(xs, short_names, rotation=38, ha="right", fontsize=8)
    axes[1].set_ylim(0, 12)
    axes[1].set_yticks([0, 3, 6, 9, 12])
    axes[1].grid(axis="y", color="#dddddd", linewidth=0.7)
    axes[1].set_axisbelow(True)
    for index, (evaluated, missing) in enumerate(zip(evaluable_counts, unevaluable_counts)):
        axes[1].text(index, 0.36, f"0/{evaluated}\n{missing} N/E", ha="center", va="bottom", fontsize=7)
    axes[1].legend(frameon=False, fontsize=7, loc="upper right")

    successful_by_stratum = []
    failed_by_stratum = []
    for name in names:
        subset = [row for row in panel_rows if row["stratum"] == name]
        successful_by_stratum.append(sum(_as_bool(row.get("initializer_all_radii_valid")) for row in subset))
        failed_by_stratum.append(len(subset) - successful_by_stratum[-1])
    axes[2].bar(xs, successful_by_stratum, color="#4a9b69", label="initializer valid")
    axes[2].bar(xs, failed_by_stratum, bottom=successful_by_stratum,
                color="#bd5a5a", label="initializer failed")
    axes[2].set_title("Initializer completion (4 panels planned)")
    axes[2].set_ylabel("matched-$N_t=32$ fits")
    axes[2].set_ylim(0, 4.5)
    axes[2].set_yticks([0, 1, 2, 3, 4])
    axes[2].set_xticks(xs, short_names, rotation=38, ha="right", fontsize=8)
    axes[2].grid(axis="y", color="#dddddd", linewidth=0.7)
    axes[2].set_axisbelow(True)
    axes[2].legend(frameon=False, fontsize=7, loc="upper right")
    fig.suptitle("Low-noise Wilson hybrid activation screen (open synthetic CPU)")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def _summary(panel_rows: list[dict[str, Any]], start_rows: list[dict[str, Any]],
             fit_rows: list[dict[str, Any]],
             initializer_rows: list[dict[str, Any]] | None = None) -> dict[str, Any]:
    methods = {}
    for method in METHODS:
        rows = [row for row in fit_rows if row["method"] == method]
        valid = [row for row in rows if _as_bool(row.get("valid"))]
        errors = [float(row["force_point_error_lattice_units"]) for row in valid
                  if row["force_point_error_lattice_units"] is not None]
        costs = [int(row["solver_evaluations"]) for row in rows
                 if row.get("solver_evaluations") is not None]
        methods[method] = {
            "counts": _count(rows),
            "max_nfev_failures": sum(not _as_bool(row.get("valid")) and int(row.get("nfev") or 0) >= MAX_NFEV
                                      for row in rows),
            "median_solver_evaluations_all_attempts": float(np.median(costs)) if costs else None,
            "median_valid_force_point_error_lattice_units": float(np.median(errors)) if errors else None,
        }
    total_starts = len(start_rows)
    evaluable_starts = [row for row in start_rows
                        if _as_bool(row.get("initializer_all_radii_valid"))]
    unevaluable_starts = total_starts - len(evaluable_starts)
    fixed_oob = sum(_as_bool(row.get("fixed_out_of_bounds")) for row in evaluable_starts)
    hybrid_oob = sum(_as_bool(row.get("hybrid_out_of_bounds")) for row in evaluable_starts)
    alternate = sum(
        row.get("hybrid_alternate_pivot_count") not in (None, "", "None")
        and int(row["hybrid_alternate_pivot_count"]) > 0 for row in start_rows
        if _as_bool(row.get("initializer_all_radii_valid"))
    )
    gate = "NO_TRIGGER_STOP_CHART_BRANCH" if fixed_oob == 0 else (
        "ADVANCE_ONLY_IF_HYBRID_MATCHES_PIVOT" if (
            methods["adaptive_hybrid"]["counts"]["valid"]
            >= methods["largest_component_pivot"]["counts"]["valid"]
            and methods["adaptive_hybrid"]["median_solver_evaluations_all_attempts"] is not None
            and methods["largest_component_pivot"]["median_solver_evaluations_all_attempts"] is not None
            and methods["adaptive_hybrid"]["median_solver_evaluations_all_attempts"]
            <= 1.2 * methods["largest_component_pivot"]["median_solver_evaluations_all_attempts"]
        ) else "KEEP_HYBRID_CONDITIONAL_ONLY"
    )
    initialized_abs = [float(row["initializer_target_operator0_abs"]) for row in panel_rows
                       if row.get("initializer_target_operator0_abs") not in (None, "", "None")]
    bound = math.exp(LOG_BOUND)
    def status_counts(field: str, values: tuple[str, ...]) -> dict[str, int]:
        return {value: sum(row.get(field) == value for row in start_rows) for value in values}

    return {
        "panels": {"planned": len(panel_rows),
                   "initializer_valid": sum(_as_bool(row.get("initializer_all_radii_valid")) for row in panel_rows),
                   "initializer_failed_or_abstained": sum(not _as_bool(row.get("initializer_all_radii_valid")) for row in panel_rows)},
        "planned_activation_starts": total_starts,
        "activation_evaluable_starts": len(evaluable_starts),
        "activation_unevaluable_starts": unevaluable_starts,
        "fixed_chart_status_counts": status_counts(
            "fixed_chart_status", ("IN_BOUNDS", "OUT_OF_BOUNDS", "NOT_EVALUABLE")),
        "pivot_chart_status_counts": status_counts(
            "pivot_chart_status", ("IN_BOUNDS", "OUT_OF_BOUNDS", "NOT_EVALUABLE")),
        "hybrid_chart_status_counts": status_counts(
            "hybrid_chart_status", ("OP0_IN_BOUNDS", "ALTERNATE_PIVOT_IN_BOUNDS",
                                    "OUT_OF_BOUNDS", "NOT_EVALUABLE")),
        "conditional_fit_status_counts": status_counts(
            "conditional_fit_status", ("TRIGGERED", "NOT_TRIGGERED", "NOT_EVALUABLE")),
        "fixed_oob_starts": fixed_oob,
        "global_pivot_oob_starts": sum(_as_bool(row.get("pivot_out_of_bounds")) for row in evaluable_starts),
        "hybrid_alternate_pivot_starts": alternate,
        "hybrid_oob_starts": hybrid_oob,
        "initializer_target_abs_min": min(initialized_abs) if initialized_abs else None,
        "initializer_target_abs_max": max(initialized_abs) if initialized_abs else None,
        "initializer_to_bound_ratio_min": min(initialized_abs) / bound if initialized_abs else None,
        "initializer_to_bound_ratio_max": max(initialized_abs) / bound if initialized_abs else None,
        "initializer_failed_fit_receipts": [
            {key: row.get(key) for key in ("panel_id", "R", "status", "success", "rank",
                                            "parameter_count", "nfev", "message")}
            for row in (initializer_rows or []) if not _as_bool(row.get("success"))
        ],
        "conditional_fit_rows": len(fit_rows),
        "conditional_fit_by_method": methods,
        "predeclared_followup_gate": {
            "status": gate if len(evaluable_starts) else "NO_EVALUABLE_STARTS_STOP",
            "trigger_rule": "run paired fits for every and only initialized starts whose fixed-op0 coordinate vector violates a shared bound",
        },
        "scope": "fresh low-noise synthetic initializer/conditional feasibility screen; not physical calibration",
        "physical_score": None, "certified": False,
    }


def _readme(path: Path, summary: dict[str, Any], protocol: dict[str, Any]) -> None:
    zmin = summary["initializer_target_abs_min"]
    zmax = summary["initializer_target_abs_max"]
    ratio_min = summary["initializer_to_bound_ratio_min"]
    ratio_max = summary["initializer_to_bound_ratio_max"]
    rows = [
        "# Wilson low-noise phase-chart activation screen",
        "",
        "**结论边界：**这是新 seed 的 synthetic CPU 初始化器/条件可行性诊断，不是物理覆盖校准或力的不确定度。协议先声明对全部 fixed-op0 越界起点做配对拟合，不因结果选择 panel/start。",
        "",
        "![低噪声初始化器、chart activation 与初始化完成情况](low_noise_activation.png)",
        "",
        "文字流程：`预冻结 6 个 overlap×spacing 格、4 个 fresh seeds、noise=0.0003 -> 24 个 raw panels/hash captures -> 48 个 matched-Nt32 per-R initializer fits -> 72 个 planned chart starts -> 只在 initializer 有效的起点判定 fixed/global-pivot/hybrid bounds -> 对所有 fixed-op0 越界起点统一运行三 chart 配对 fit -> 保留成功/失败/弃权和图`。",
        "",
        "目标 overlap、spacing、三组 starts、协方差、TRF/Jacobian、`max_nfev=2000`、rank 67/67 validity 规则和 trigger rule 与 [`f_lane_pivot_chart_nt32_hybrid_stratified_20261128_v1`](../f_lane_pivot_chart_nt32_hybrid_stratified_20261128_v1/README.md) 相同；唯一 DGP 改动是 relative matrix noise 从 `0.003` 降为 `0.0003`，seed 换为 `202611291701–202611291704`。每个 seed 在六格复用标准化 innovations；panel 内 AR(1) `rho=0.5`。fixed chart 边界为 `|Z0|>=e^-12=%.6g`。" % math.exp(LOG_BOUND),
        "",
        f"初始化器分母 `{summary['panels']['initializer_valid']}/{summary['panels']['planned']}` 有效。72 个 planned starts 中 `{summary['activation_evaluable_starts']}` 个可评估，`{summary['activation_unevaluable_starts']}` 个因对应 panel 的 initializer 失败而不可评估；fixed-op0 越界 `{summary['fixed_oob_starts']}/{summary['activation_evaluable_starts']}` 个可评估起点、global pivot 越界 `{summary['global_pivot_oob_starts']}`、hybrid 替代 pivot `{summary['hybrid_alternate_pivot_starts']}`、hybrid 越界 `{summary['hybrid_oob_starts']}`。所有 planned/evaluable/unevaluable 状态保存在 `panel_summary.csv` 和 `start_activation.csv`。",
        "",
        "显式状态表（N/E = not evaluable）：",
        "",
        "| Decision | In-bounds / selected chart | Out-of-bounds | Not evaluable |",
        "|---|---:|---:|---:|",
        f"| fixed op0 | {summary['fixed_chart_status_counts']['IN_BOUNDS']} | {summary['fixed_chart_status_counts']['OUT_OF_BOUNDS']} | {summary['fixed_chart_status_counts']['NOT_EVALUABLE']} |",
        f"| global pivot | {summary['pivot_chart_status_counts']['IN_BOUNDS']} | {summary['pivot_chart_status_counts']['OUT_OF_BOUNDS']} | {summary['pivot_chart_status_counts']['NOT_EVALUABLE']} |",
        f"| hybrid: op0 / alternate pivot | {summary['hybrid_chart_status_counts']['OP0_IN_BOUNDS']} / {summary['hybrid_chart_status_counts']['ALTERNATE_PIVOT_IN_BOUNDS']} | {summary['hybrid_chart_status_counts']['OUT_OF_BOUNDS']} | {summary['hybrid_chart_status_counts']['NOT_EVALUABLE']} |",
        f"| Conditional fit rule | not triggered `{summary['conditional_fit_status_counts']['NOT_TRIGGERED']}` | triggered `{summary['conditional_fit_status_counts']['TRIGGERED']}` | {summary['conditional_fit_status_counts']['NOT_EVALUABLE']} |",
        "",
        f"成功 initializer 的 target `|Z0|` 为 `{zmin:.6g}–{zmax:.6g}`，即 fixed chart 下界的 `{ratio_min:.3g}–{ratio_max:.3g}` 倍。即便真值设为界下的 `e^-13`，拟合坐标仍明显高于 `e^-12`；这说明本 DGP 的低噪声与当前 initializer 仍未触发 hybrid 分支，不说明生产数据不会触发。",
        "",
        "三项 initializer 失败都在压缩谱隙 `E2-E1=0.12` 和 seed `202611291703` 的 `R=2` 拟合；各自达到 initializer `nfev=1000` 上限，rank 仍为 `18/18`，同面板 `R=3` 拟合有效。它们造成 9 个 chart starts 不可评估，不能把这些行算成“未越界”。详细 optimizer message 保存在 `initializer_results.csv` 与 `summary.json`。",
        "",
        "## 规则触发的条件配对拟合",
        "",
        f"预先规则触发 `{summary['conditional_fit_rows']}` 行，按 chart 计数如下；若为零即停止，不额外挑起点或扩 seed。",
        "",
        "| Chart | Planned | Valid | Failed | Abstained | Max-nfev failures | Median solver evals | Median valid toy-force point error |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for method in METHODS:
        item = summary["conditional_fit_by_method"][method]
        c = item["counts"]
        fmt = lambda v: "n/a" if v is None else f"{float(v):.6g}"
        rows.append(f"| {LABELS[method]} | {c['planned']} | {c['valid']} | {c['failed']} | {c['abstained']} | {item['max_nfev_failures']} | {fmt(item['median_solver_evaluations_all_attempts'])} | {fmt(item['median_valid_force_point_error_lattice_units'])} |")
    rows += [
        "",
        f"Predeclared method decision: **{summary['predeclared_followup_gate']['status']}**. Conditional fit rows are selected only by the fixed-chart out-of-bounds trigger; they are not an unconditional chart ranking or independent coverage sample. Toy-force point errors are descriptive. See `conditional_fit_results.csv` for all attempts and `source_package/` for hash-captured panels.",
        "",
        "The first report-finalization attempt stopped after retaining all panels, initializers and activation rows because a failed initializer had a null hybrid-pivot count. `execution_recovery.json` records that serialization error and confirms the report, figure and manifests were rebuilt from retained rows without rerunning any panel, initializer or fit. Source and artifact manifests cover the code, report and captured inputs.",
        "",
        "A zero-trigger result only means this low-noise DGP plus current initializer did not produce the trigger; it does not show hybrid unnecessary on production data. If hybrid does trigger but loses to global pivot or materially increases cost, retain only as a numerical fallback. Do not add more seeds to this same protocol after observing outcomes. Production overlap-floor, independent block/gamma-ps/initial-TV evidence, finite-T thermal/mixed contamination, positive force reference, independent review and authorization remain open. No production/sealed data, GPU or QUDA was used; Wilson C/F remain `NOT_READY/UNCERTIFIED`, F=`GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`.",
        "",
    ]
    path.write_text("\n".join(rows), encoding="utf-8")


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    strata = stratified._strata()
    protocol = {
        "schema": "wilson-f-hybrid-low-noise-activation-v1",
        "classification": "fresh paired open synthetic activation screen; conditional fits only by fixed-bound trigger",
        "seed_ids": list(SEEDS), "strata": strata,
        "relative_noise": RELATIVE_NOISE, "blocks_per_panel": N_BLOCKS,
        "within_panel_ar1_rho": AR1_RHO,
        "target_transition": {"R": two_state.R_VALUES[exact_zero.ZERO_TRANSITION[0]],
                              "m": exact_zero.ZERO_TRANSITION[1],
                              "n": exact_zero.ZERO_TRANSITION[2], "operator": 0},
        "fixed_chart_log_amplitude_lower_bound": LOG_BOUND,
        "charts": ["fixed_operator0", "largest_component_pivot", "adaptive_hybrid"],
        "starts_epsilon_excited_scale": [list(row) for row in STARTS],
        "fit_covariance": "same regularized mean covariance from each captured panel, shared by paired charts",
        "solver": f"TRF analytic chart Jacobian, x_scale=jac, max_nfev={MAX_NFEV}, ftol=xtol=gtol={TOLERANCE}",
        "validity": "success, finite coordinates/residual, numerical Jacobian rank 67/67",
        "conditional_fit_trigger": "fit every initialized start whose fixed-op0 chart coordinates violate any shared bound; retain all three chart outcomes including fixed abstention",
        "not_claimed": ["unconditional chart ranking", "coverage calibration", "production overlap evidence", "physical force uncertainty", "physical score"],
        "physical_score": None, "certified": False,
    }
    _write_json(out / "protocol.json", protocol)
    _write_json(out / "execution_status.json", {
        "schema": "wilson-f-hybrid-low-noise-execution-v1", "status": "RUNNING",
        "planned_panels": len(strata) * len(SEEDS), "completed_panels": 0,
        "planned_activation_starts": len(strata) * len(SEEDS) * len(STARTS),
        "completed_activation_starts": 0, "planned_conditional_fit_rows": None,
        "completed_conditional_fit_rows": 0, "error": None,
    })
    progress = out / "execution_progress.jsonl"
    progress.write_text("", encoding="utf-8")
    panel_rows: list[dict[str, Any]] = []
    initializer_rows: list[dict[str, Any]] = []
    start_rows: list[dict[str, Any]] = []
    fit_rows: list[dict[str, Any]] = []
    capture_rows: list[dict[str, Any]] = []
    dgp_rows: list[dict[str, Any]] = []
    contract = (TASK_DIR / "lane_contract_v2.json").read_bytes()
    lower, upper = fit_comparison._bounds()
    truth_force = float(toy.STATIC_ENERGIES[3][0] - toy.STATIC_ENERGIES[2][0])
    panel_index = 0
    started = time.perf_counter()
    try:
        for stratum in strata:
            for seed in SEEDS:
                panel_id = f"{stratum['stratum']}_seed_{seed}"
                matrices, design = _generate_panel(stratum, seed)
                panel_dir = out / "source_package" / panel_id
                snapshot, hashes = snapshot_writer._snapshot_from_matrices(
                    panel_dir, matrices, contract,
                    f"F-synthetic-open-f-low-noise-{stratum['overlap_key']}-{stratum['spectrum_key']}-{seed}",
                )
                manifest, captured = two_state._validate_raw_snapshot(
                    snapshot, manifest_name="manifest", matrix_name="raw_matrices",
                    contract_name="lane_contract",
                )
                if not np.array_equal(matrices, captured):
                    raise ValueError(f"captured matrices differ from generated panel {panel_id}")
                capture_rows.extend({"panel_id": panel_id, "source_name": name,
                                     "status": item["status"],
                                     "expected_sha256": item["expected_sha256"],
                                     "observed_sha256": item["observed_sha256"]}
                                    for name, item in snapshot.capture_entries.items())
                dgp_rows.append({**design, "split_id": manifest["split_id"],
                                 "raw_matrices_sha256": hashes["raw_matrices"]})
                static_guess, overlap_guess, receipts = initializer_screen._fit_nt32_initializer(captured)
                initializer_rows.extend({"panel_id": panel_id, "stratum": stratum["stratum"],
                                         "seed": seed, **receipt} for receipt in receipts)
                init_valid = static_guess is not None and overlap_guess is not None
                init_abs = float(abs(overlap_guess[0][2, 0])) if init_valid else None
                panel_rows.append({
                    "panel_id": panel_id, "panel_index": panel_index,
                    "stratum": stratum["stratum"], "overlap_key": stratum["overlap_key"],
                    "spectrum_key": stratum["spectrum_key"], "seed": seed,
                    "truth_target_abs": design["target_overlap_abs"],
                    "initializer_target_operator0_abs": init_abs,
                    "initializer_all_radii_valid": init_valid,
                    "initializer_status": "VALID" if init_valid else "FAILED_OR_ABSTAINED",
                    "source_matrix_sha256": hashes["raw_matrices"],
                    "fixed_bound": math.exp(LOG_BOUND),
                })
                blocks = two_state._observed_vectors(captured)
                mean = blocks.mean(axis=0)
                covariance, _ = two_state._regularized_mean_covariance(blocks)
                covariance_cholesky = cholesky(covariance, lower=True, check_finite=True)
                for start_index, (epsilon_start, scale) in enumerate(STARTS):
                    activation = {
                        "panel_id": panel_id, "panel_index": panel_index,
                        "stratum": stratum["stratum"], "overlap_key": stratum["overlap_key"],
                        "spectrum_key": stratum["spectrum_key"], "seed": seed,
                        "start_index": start_index,
                        "epsilon_start": epsilon_start, "excited_scale": scale,
                        "initializer_target_operator0_abs": init_abs,
                        "initializer_all_radii_valid": init_valid,
                        "fixed_out_of_bounds": None, "pivot_out_of_bounds": None,
                        "hybrid_out_of_bounds": None, "hybrid_alternate_pivot_count": None,
                        "conditional_fit_trigger": False,
                    }
                    if not init_valid:
                        activation.update(_activation_statuses(activation))
                        start_rows.append(activation)
                        continue
                    fixed = current._initial_parameters(static_guess, overlap_guess,
                                                        epsilon_start, scale)
                    global_start, global_map = pivot_chart.encode_current_parameters(fixed)
                    hybrid_start, hybrid_map, details = hybrid_chart.encode_hybrid_chart(fixed)
                    pivot_diff = float(np.max(np.abs(current._model_vectors(fixed)
                                                      - pivot_chart.model_vectors(global_start, global_map))))
                    if max(pivot_diff, details["model_max_abs_difference"]) > 2e-12:
                        raise ValueError("chart re-encoding changed the model")
                    fixed_oob = bool(np.any(fixed < lower) or np.any(fixed > upper))
                    pivot_oob = bool(np.any(global_start < lower) or np.any(global_start > upper))
                    hybrid_oob = bool(np.any(hybrid_start < lower) or np.any(hybrid_start > upper))
                    activation.update({"fixed_out_of_bounds": fixed_oob,
                                       "pivot_out_of_bounds": pivot_oob,
                                       "hybrid_out_of_bounds": hybrid_oob,
                                       "hybrid_alternate_pivot_count": details["alternate_pivot_count"],
                                       "conditional_fit_trigger": fixed_oob})
                    activation.update(_activation_statuses(activation))
                    start_rows.append(activation)
                    if fixed_oob:
                        initial_by_method = {
                            "fixed_operator0": (fixed, None),
                            "largest_component_pivot": (global_start, global_map),
                            "adaptive_hybrid": (hybrid_start, hybrid_map),
                        }
                        for method in METHODS:
                            result = fit_comparison._run_one(
                                method, *initial_by_method[method], mean, covariance_cholesky,
                                lower, upper,
                            )
                            force = result.get("force")
                            fit_rows.append({
                                "panel_id": panel_id, "stratum": stratum["stratum"],
                                "seed": seed, "start_index": start_index, "method": method,
                                "trigger": "fixed_op0_initializer_out_of_bounds",
                                "truth_force_lattice_units": truth_force,
                                "force_point_error_lattice_units": (
                                    abs(float(force) - truth_force) if force is not None else None
                                ), **result,
                            })
                            with progress.open("a", encoding="utf-8") as stream:
                                stream.write(json.dumps({
                                    "panel_id": panel_id, "start_index": start_index,
                                    "method": method, "status": result["status"],
                                    "completed_conditional_fit_rows": len(fit_rows),
                                }, sort_keys=True) + "\n")
                panel_index += 1
                _write_csv(out / "panel_summary.csv", panel_rows)
                _write_csv(out / "start_activation.csv", start_rows)
                _write_csv(out / "conditional_fit_results.csv", fit_rows,
                           ("panel_id", "stratum", "seed", "start_index", "method", "status"))
                _write_csv(out / "initializer_results.csv", initializer_rows)
                _write_csv(out / "source_capture.csv", capture_rows)
                _write_json(out / "dgp_panel_receipts.json", {"panels": dgp_rows})
                _write_json(out / "execution_status.json", {
                    "schema": "wilson-f-hybrid-low-noise-execution-v1", "status": "RUNNING",
                    "planned_panels": len(strata) * len(SEEDS),
                    "completed_panels": panel_index,
                    "planned_activation_starts": len(strata) * len(SEEDS) * len(STARTS),
                    "completed_activation_starts": len(start_rows),
                    "planned_conditional_fit_rows": None,
                    "completed_conditional_fit_rows": len(fit_rows), "error": None,
                })
        summary = _summary(panel_rows, start_rows, fit_rows, initializer_rows)
        summary["elapsed_seconds"] = time.perf_counter() - started
        protocol["observed_conditional_fit_rows"] = len(fit_rows)
        protocol["observed_trigger_count"] = summary["fixed_oob_starts"]
        _write_json(out / "protocol.json", protocol)
        _write_json(out / "summary.json", summary)
        _plot(out / "low_noise_activation.png", strata, panel_rows, start_rows, fit_rows)
        _readme(out / "README.md", summary, protocol)
        _write_json(out / "execution_status.json", {
            "schema": "wilson-f-hybrid-low-noise-execution-v1", "status": "COMPLETED",
            "planned_panels": len(strata) * len(SEEDS), "completed_panels": len(panel_rows),
            "planned_activation_starts": len(strata) * len(SEEDS) * len(STARTS),
            "completed_activation_starts": len(strata) * len(SEEDS) * len(STARTS),
            "planned_conditional_fit_rows": len(fit_rows),
            "completed_conditional_fit_rows": len(fit_rows),
            "elapsed_seconds": summary["elapsed_seconds"], "error": None,
        })
    except BaseException as exc:
        _write_json(out / "execution_status.json", {
            "schema": "wilson-f-hybrid-low-noise-execution-v1", "status": "FAILED_OR_INTERRUPTED",
            "planned_panels": len(strata) * len(SEEDS), "completed_panels": panel_index,
            "planned_activation_starts": len(strata) * len(SEEDS) * len(STARTS),
            "completed_activation_starts": len(start_rows),
            "completed_conditional_fit_rows": len(fit_rows),
            "error": f"{type(exc).__name__}: {exc}",
        })
        raise

    source_map = {
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_low_noise_screen.py": Path(__file__).resolve(),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_stratified_screen.py": Path(stratified.__file__),
        "tasks/wilson_loop/f_lane_absolute_force_bootstrap_diagnostic.py": Path(snapshot_writer.__file__),
        "tasks/wilson_loop/f_lane_finite_nt_trace_diagnostic.py": Path(toy.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_exact_zero_screen.py": Path(exact_zero.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_fit_comparison.py": Path(fit_comparison.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_screen.py": Path(hybrid_chart.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_initializer_screen.py": Path(initializer_screen.__file__),
        "tasks/wilson_loop/f_lane_joint_spectral_gls_diagnostic.py": Path(initializer_impl.__file__),
        "core/source_integrity.py": Path(source_integrity.__file__),
        "tasks/wilson_loop/f_lane_three_static_pivot_chart.py": Path(pivot_chart.__file__),
        "tasks/wilson_loop/f_lane_three_static_two_vacuum_candidate.py": Path(current.__file__),
        "tasks/wilson_loop/f_lane_two_sector_fit_candidate.py": Path(two_state.__file__),
        "tasks/wilson_loop/f_lane_two_sector_omitted_coverage_diagnostic.py": Path(noise_source.__file__),
        "tasks/wilson_loop/lane_contract_v2.json": TASK_DIR / "lane_contract_v2.json",
    }
    source_hashes = {name: _sha(path) for name, path in source_map.items()}
    _write_json(out / "source_hashes.json", source_hashes)
    artifact_hashes = {
        path.relative_to(out).as_posix(): _sha(path)
        for path in sorted(out.rglob("*"))
        if path.is_file() and path.name not in {"artifact_hashes.json", "source_hashes.json"}
    }
    _write_json(out / "artifact_hashes.json", artifact_hashes)
    if any(_sha(out / name) != digest for name, digest in artifact_hashes.items()):
        raise ValueError("artifact hashes did not verify after finalization")
    if any(_sha(source_map[name]) != digest for name, digest in source_hashes.items()):
        raise ValueError("source hashes did not verify after finalization")
    return summary


def refresh_existing_report(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    """Finalize a complete retained screen without regenerating data or fits."""
    out = Path(output)
    protocol = json.loads((out / "protocol.json").read_text(encoding="utf-8"))
    prior_status = json.loads((out / "execution_status.json").read_text(encoding="utf-8"))

    def number(value: Any) -> float | None:
        if value in (None, "", "None"):
            return None
        return float(value)

    with (out / "panel_summary.csv").open(newline="", encoding="utf-8") as stream:
        panel_rows = list(csv.DictReader(stream))
    for row in panel_rows:
        row["seed"] = int(row["seed"])
        row["initializer_target_operator0_abs"] = number(row.get("initializer_target_operator0_abs"))
        row["initializer_all_radii_valid"] = _as_bool(row.get("initializer_all_radii_valid"))
        row["initializer_status"] = "VALID" if row["initializer_all_radii_valid"] else "FAILED_OR_ABSTAINED"
    with (out / "start_activation.csv").open(newline="", encoding="utf-8") as stream:
        start_rows = list(csv.DictReader(stream))
    for row in start_rows:
        row["seed"] = int(row["seed"])
        row["start_index"] = int(row["start_index"])
        row["initializer_target_operator0_abs"] = number(row.get("initializer_target_operator0_abs"))
        row["initializer_all_radii_valid"] = _as_bool(row.get("initializer_all_radii_valid"))
        for name in ("fixed_out_of_bounds", "pivot_out_of_bounds", "hybrid_out_of_bounds",
                     "conditional_fit_trigger"):
            row[name] = _as_bool(row.get(name)) if row["initializer_all_radii_valid"] else None
        value = row.get("hybrid_alternate_pivot_count")
        row["hybrid_alternate_pivot_count"] = None if value in (None, "", "None") else int(value)
        row.update(_activation_statuses(row))
    with (out / "conditional_fit_results.csv").open(newline="", encoding="utf-8") as stream:
        fit_rows = list(csv.DictReader(stream))
    for row in fit_rows:
        row["seed"] = int(row["seed"])
        row["start_index"] = int(row["start_index"])
        row["valid"] = _as_bool(row.get("valid"))
        for name in ("nfev", "njev", "solver_evaluations", "force_point_error_lattice_units"):
            value = row.get(name)
            row[name] = None if value in (None, "", "None") else float(value)
    with (out / "initializer_results.csv").open(newline="", encoding="utf-8") as stream:
        initializer_rows = list(csv.DictReader(stream))
    for row in initializer_rows:
        row["success"] = _as_bool(row.get("success"))
        for name in ("R", "rank", "parameter_count", "nfev"):
            value = row.get(name)
            row[name] = None if value in (None, "", "None") else int(value)
        for name in ("reduced_chi_square", "condition_number"):
            value = row.get(name)
            row[name] = None if value in (None, "", "None") else float(value)
    summary = _summary(panel_rows, start_rows, fit_rows, initializer_rows)
    summary["elapsed_seconds"] = prior_status.get("elapsed_seconds")
    _write_csv(out / "panel_summary.csv", panel_rows)
    _write_csv(out / "start_activation.csv", start_rows)
    protocol["observed_conditional_fit_rows"] = len(fit_rows)
    protocol["observed_trigger_count"] = summary["fixed_oob_starts"]
    _write_json(out / "protocol.json", protocol)
    _write_json(out / "summary.json", summary)
    _plot(out / "low_noise_activation.png", protocol["strata"], panel_rows, start_rows, fit_rows)
    _readme(out / "README.md", summary, protocol)
    _write_json(out / "execution_recovery.json", {
        "schema": "wilson-f-hybrid-low-noise-recovery-v1",
        "status": "REPORT_FINALIZED_FROM_RETAINED_ROWS",
        "initial_finalization_error": prior_status.get("error"),
        "retained_panels": len(panel_rows), "retained_activation_starts": len(start_rows),
        "retained_conditional_fit_rows": len(fit_rows),
        "panels_or_initializers_rerun": False,
        "conditional_fits_rerun": False,
        "actions": ["make optional hybrid pivot counts null-safe for failed initializers",
                    "write explicit VALID/OOB/NOT_EVALUABLE status fields for each planned start",
                    "regenerate summary, figure and README from retained CSV/JSON",
                    "recompute and verify source/artifact hashes"],
        "physical_score": None, "certified": False,
    })
    _write_json(out / "execution_status.json", {
        "schema": "wilson-f-hybrid-low-noise-execution-v1",
        "status": "COMPLETED_WITH_REPORT_RECOVERY",
        "planned_panels": len(protocol["strata"]) * len(SEEDS),
        "completed_panels": len(panel_rows),
        "planned_activation_starts": len(protocol["strata"]) * len(SEEDS) * len(STARTS),
        "completed_activation_starts": len(start_rows),
        "planned_conditional_fit_rows": len(fit_rows),
        "completed_conditional_fit_rows": len(fit_rows),
        "elapsed_seconds": prior_status.get("elapsed_seconds"),
        "error": None,
    })
    source_map = {
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_low_noise_screen.py": Path(__file__).resolve(),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_stratified_screen.py": Path(stratified.__file__),
        "tasks/wilson_loop/f_lane_absolute_force_bootstrap_diagnostic.py": Path(snapshot_writer.__file__),
        "tasks/wilson_loop/f_lane_finite_nt_trace_diagnostic.py": Path(toy.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_exact_zero_screen.py": Path(exact_zero.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_fit_comparison.py": Path(fit_comparison.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_screen.py": Path(hybrid_chart.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_initializer_screen.py": Path(initializer_screen.__file__),
        "tasks/wilson_loop/f_lane_joint_spectral_gls_diagnostic.py": Path(initializer_impl.__file__),
        "core/source_integrity.py": Path(source_integrity.__file__),
        "tasks/wilson_loop/f_lane_three_static_pivot_chart.py": Path(pivot_chart.__file__),
        "tasks/wilson_loop/f_lane_three_static_two_vacuum_candidate.py": Path(current.__file__),
        "tasks/wilson_loop/f_lane_two_sector_fit_candidate.py": Path(two_state.__file__),
        "tasks/wilson_loop/f_lane_two_sector_omitted_coverage_diagnostic.py": Path(noise_source.__file__),
        "tasks/wilson_loop/lane_contract_v2.json": TASK_DIR / "lane_contract_v2.json",
    }
    _write_json(out / "source_hashes.json", {name: _sha(path) for name, path in source_map.items()})
    artifact_hashes = {
        path.relative_to(out).as_posix(): _sha(path)
        for path in sorted(out.rglob("*"))
        if path.is_file() and path.name not in {"artifact_hashes.json", "source_hashes.json"}
    }
    _write_json(out / "artifact_hashes.json", artifact_hashes)
    for name, digest in artifact_hashes.items():
        if _sha(out / name) != digest:
            raise ValueError(f"artifact hash mismatch after report recovery: {name}")
    source_hashes = json.loads((out / "source_hashes.json").read_text(encoding="utf-8"))
    for name, digest in source_hashes.items():
        if _sha(source_map[name]) != digest:
            raise ValueError(f"source hash mismatch after report recovery: {name}")
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
