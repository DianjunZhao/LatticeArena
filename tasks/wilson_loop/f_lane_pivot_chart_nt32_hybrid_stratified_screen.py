"""Stratified open-toy screen for Wilson F-lane phase-chart boundaries.

This is a paired numerical feasibility diagnostic only. It does not estimate
physical coverage, production contamination, or an absolute force uncertainty.
"""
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
from tasks.wilson_loop import f_lane_pivot_chart_nt32_initializer_screen as initializer_screen
from tasks.wilson_loop import f_lane_joint_spectral_gls_diagnostic as initializer_impl
from tasks.wilson_loop import f_lane_three_static_pivot_chart as pivot_chart
from tasks.wilson_loop import f_lane_three_static_two_vacuum_candidate as current
from tasks.wilson_loop import f_lane_two_sector_fit_candidate as two_state
from tasks.wilson_loop import f_lane_two_sector_omitted_coverage_diagnostic as noise_source


TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "f_lane_pivot_chart_nt32_hybrid_stratified_20261128_v1"
SEEDS = (202611281701, 202611281702, 202611281703, 202611281704)
OVERLAP_LEVELS = {
    "exact_zero": None,
    "below_fixed_bound_e_minus_13": -13.0,
    "above_fixed_bound_e_minus_11": -11.0,
}
N_BLOCKS = 96
AR1_RHO = 0.5
RELATIVE_NOISE = 0.003
NEAR_DEGENERATE_GAP = 0.12
MAX_NFEV = 2000
TOLERANCE = 1e-10
STARTS = initializer_screen.STARTS
METHODS = ("fixed_operator0", "largest_component_pivot", "adaptive_hybrid")
METHOD_LABELS = {
    "fixed_operator0": "fixed op0",
    "largest_component_pivot": "largest pivot",
    "adaptive_hybrid": "hybrid",
}
LOG_BOUND = -12.0


def _sha_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError(f"refusing to write empty result table: {path.name}")
    fields = list(dict.fromkeys(name for row in rows for name in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _strata() -> list[dict[str, Any]]:
    reference_gap = float(toy.STATIC_ENERGIES[two_state.R_VALUES[0]][2]
                         - toy.STATIC_ENERGIES[two_state.R_VALUES[0]][1])
    rows = []
    for overlap_key, log_amplitude in OVERLAP_LEVELS.items():
        for spectrum_key, target_gap in (
            ("nominal_spacing", reference_gap),
            ("compressed_spacing", NEAR_DEGENERATE_GAP),
        ):
            rows.append({
                "stratum": f"{overlap_key}__{spectrum_key}",
                "overlap_key": overlap_key,
                "log10_target_overlap": (
                    None if log_amplitude is None else log_amplitude / math.log(10.0)
                ),
                "target_overlap_abs": (
                    0.0 if log_amplitude is None else float(math.exp(log_amplitude))
                ),
                "spectrum_key": spectrum_key,
                "target_excited_state_gap": float(target_gap),
                "target_log_amplitude": log_amplitude,
            })
    return rows


def _truth(stratum: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, float]:
    static, overlaps, epsilon = exact_zero._truth()
    static = static.copy()
    overlaps = overlaps.copy()
    target_r, target_m, target_n = exact_zero.ZERO_TRANSITION
    log_amplitude = stratum["target_log_amplitude"]
    if log_amplitude is None:
        overlaps[target_r, target_m, target_n, 0] = 0.0 + 0.0j
    else:
        original = overlaps[target_r, target_m, target_n, 0]
        amplitude = math.exp(float(log_amplitude))
        overlaps[target_r, target_m, target_n, 0] = amplitude * np.exp(1j * np.angle(original))
    # Change only the target R's excited-state spacing; ground energies and the
    # force estimand remain unchanged across the paired spectrum strata.
    static[target_r, 2] = static[target_r, 1] + stratum["target_excited_state_gap"]
    if abs(overlaps[target_r, target_m, target_n, 1]) == 0.0 or \
            abs(overlaps[target_r, target_m, target_n, 2]) == 0.0:
        raise AssertionError("operator-1 and operator-2 phase anchors must remain nonzero")
    if not np.all(np.diff(static, axis=1) > 0.0):
        raise ValueError("DGP static energies must remain strictly ordered")
    return static, overlaps, epsilon


def _mean_matrices(static: np.ndarray, overlaps: np.ndarray, epsilon: float) -> np.ndarray:
    vacuum = np.asarray((0.0, epsilon), dtype=np.float64)
    means = np.empty(
        (len(two_state.NT_VALUES), len(two_state.R_VALUES), len(two_state.T_VALUES), 3, 3),
        dtype=np.complex128,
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
                    "mn,mni,mnj->ij", weights, overlaps[ri], overlaps[ri].conj(),
                    optimize=True,
                )
    return means


def _generate_panel(stratum: dict[str, Any], seed: int
                    ) -> tuple[np.ndarray, dict[str, Any]]:
    static, overlaps, epsilon = _truth(stratum)
    means = _mean_matrices(static, overlaps, epsilon)
    rng = np.random.default_rng(seed)
    matrices = np.empty(
        (N_BLOCKS, len(two_state.NT_VALUES), len(two_state.R_VALUES),
         len(two_state.T_VALUES), 3, 3), dtype=np.complex128,
    )
    innovation_scale = math.sqrt(1.0 - AR1_RHO ** 2)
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
                        AR1_RHO * sequence[block - 1]
                        + innovation_scale * innovations[block]
                    )
                matrices[:, nti, ri, ti] = mean + sigma * sequence
    target_r, target_m, target_n = exact_zero.ZERO_TRANSITION
    protocol = {
        "stratum": stratum["stratum"], "seed": int(seed),
        "blocks": N_BLOCKS, "ar1_rho": AR1_RHO,
        "relative_noise_per_matrix": RELATIVE_NOISE,
        "target_transition": {
            "R": two_state.R_VALUES[target_r], "vacuum_state": target_m,
            "static_state": target_n, "operator_index": 0,
        },
        "target_overlap_operator0_abs": float(abs(overlaps[target_r, target_m, target_n, 0])),
        "phase_anchor_operator1_abs": float(abs(overlaps[target_r, target_m, target_n, 1])),
        "phase_anchor_operator2_abs": float(abs(overlaps[target_r, target_m, target_n, 2])),
        "target_R_static_energies": static[target_r].tolist(),
        "force_truth_lattice_units": float(static[1, 0] - static[0, 0]),
        "truth_used_for_initialization": False,
    }
    return matrices, protocol


def _count(rows: list[dict[str, Any]]) -> dict[str, int]:
    valid = sum(bool(row["valid"]) for row in rows)
    abstained = sum(str(row["status"]).startswith("ABSTAIN") for row in rows)
    return {"planned": len(rows), "valid": valid,
            "failed": len(rows) - valid - abstained, "abstained": abstained}


def _metrics(rows: list[dict[str, Any]]) -> dict[str, Any]:
    valid = [row for row in rows if row["valid"]]
    errors = [float(row["force_point_error_lattice_units"]) for row in valid
              if row["force_point_error_lattice_units"] is not None]
    evaluations = [int(row["solver_evaluations"]) for row in rows
                   if row.get("solver_evaluations") is not None]
    conditions = [float(row["condition_number"]) for row in valid
                  if row.get("condition_number") is not None]
    return {
        "counts": _count(rows),
        "max_nfev_failures": sum(
            (not row["valid"]) and int(row.get("nfev") or 0) >= MAX_NFEV for row in rows
        ),
        "median_solver_evaluations_all_attempts": (
            float(np.median(evaluations)) if evaluations else None
        ),
        "median_valid_condition_number": float(np.median(conditions)) if conditions else None,
        "median_valid_force_point_error_lattice_units": (
            float(np.median(errors)) if errors else None
        ),
    }


def _plot(path: Path, strata: list[dict[str, Any]], panel_rows: list[dict[str, Any]],
          fit_rows: list[dict[str, Any]]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(17.0, 5.4))
    colors = {"fixed_operator0": "#3978a8", "largest_component_pivot": "#d07a2d",
              "adaptive_hybrid": "#4a9b69"}
    overlap_labels = {
        "exact_zero": r"$|Z_0|=0$",
        "below_fixed_bound_e_minus_13": r"$|Z_0|=e^{-13}$",
        "above_fixed_bound_e_minus_11": r"$|Z_0|=e^{-11}$",
    }
    spacing_labels = {"nominal_spacing": "nominal spacing",
                      "compressed_spacing": "compressed spacing"}
    labels = [f"{overlap_labels[item['overlap_key']]}\n{spacing_labels[item['spectrum_key']]}"
              for item in strata]
    xs = np.arange(len(labels))
    width = 0.24
    for mi, method in enumerate(METHODS):
        rates = []
        for item in strata:
            rows = [row for row in fit_rows
                    if row["stratum"] == item["stratum"] and row["method"] == method]
            counts = _count(rows)
            rates.append(counts["valid"] / counts["planned"] if counts["planned"] else 0.0)
        axes[0].bar(xs + (mi - 1) * width, rates, width,
                    color=colors[method], label=METHOD_LABELS[method])
    axes[0].set_ylim(0.0, 1.05)
    axes[0].set_ylabel("valid fits / 12 planned")
    axes[0].set_title("Full-fit completion by stratum")
    axes[0].set_xticks(xs, labels, rotation=55, ha="right", fontsize=7)
    axes[0].legend(frameon=False, fontsize=8)

    marker_by_spectrum = {"nominal_spacing": "o", "compressed_spacing": "s"}
    color_by_overlap = {
        "exact_zero": "#643a8d",
        "below_fixed_bound_e_minus_13": "#bf5555",
        "above_fixed_bound_e_minus_11": "#277a6a",
    }
    seed_offset = {seed: (index - (len(SEEDS) - 1) / 2) * 0.035
                   for index, seed in enumerate(SEEDS)}
    for row in panel_rows:
        item = next(s for s in strata if s["stratum"] == row["stratum"])
        index = strata.index(item)
        axes[1].scatter(
            index + seed_offset[int(row["seed"])], row["initializer_target_operator0_abs"],
            marker=marker_by_spectrum[item["spectrum_key"]],
            color=color_by_overlap[item["overlap_key"]], s=34,
        )
    axes[1].axhline(math.exp(LOG_BOUND), color="#222222", linestyle="--",
                    label=r"fixed-chart lower bound $e^{-12}$")
    axes[1].text(len(strata) - 0.75, math.exp(LOG_BOUND) * 1.15,
                 r"fixed bound $e^{-12}$", fontsize=7, ha="right", va="bottom")
    axes[1].set_yscale("log")
    axes[1].set_ylim(2e-7, 0.25)
    axes[1].set_ylabel(r"$N_t=32$ initialized target $|Z_0|$")
    axes[1].set_title("Initializer output versus fixed-chart bound")
    axes[1].set_xticks(xs, labels, rotation=55, ha="right", fontsize=7)

    for mi, method in enumerate(METHODS):
        medians = []
        for item in strata:
            vals = [int(row["solver_evaluations"]) for row in fit_rows
                    if row["stratum"] == item["stratum"] and row["method"] == method
                    and row.get("solver_evaluations") is not None]
            medians.append(float(np.median(vals)) if vals else np.nan)
        axes[2].plot(xs, medians, marker="o", color=colors[method],
                     label=METHOD_LABELS[method])
    axes[2].set_ylabel(r"median $n_{fev}+n_{jev}$ across planned starts")
    axes[2].set_title("Solver cost (failed attempts retained)")
    axes[2].set_xticks(xs, labels, rotation=55, ha="right", fontsize=7)
    axes[2].legend(frameon=False, fontsize=8)
    fig.suptitle("Wilson phase-chart boundary screen: 4 paired seeds per cell (synthetic CPU)")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def _summary(strata: list[dict[str, Any]], panel_rows: list[dict[str, Any]],
             fit_rows: list[dict[str, Any]]) -> dict[str, Any]:
    by_stratum: dict[str, Any] = {}
    for item in strata:
        name = item["stratum"]
        cell_rows = [row for row in fit_rows if row["stratum"] == name]
        by_stratum[name] = {
            method: _metrics([row for row in cell_rows if row["method"] == method])
            for method in METHODS
        }
    by_method = {
        method: _metrics([row for row in fit_rows if row["method"] == method])
        for method in METHODS
    }
    # This is a predeclared screening gate only. With four paired seeds per
    # cell, neither it nor the point errors can support an estimator claim.
    checks = []
    for item in strata:
        name = item["stratum"]
        cell = by_stratum[name]
        pivot = cell["largest_component_pivot"]
        hybrid = cell["adaptive_hybrid"]
        checks.append({
            "stratum": name,
            "hybrid_completion_not_below_global_pivot": (
                hybrid["counts"]["valid"] >= pivot["counts"]["valid"]
            ),
            "hybrid_max_nfev_failures_not_above_global_pivot": (
                hybrid["max_nfev_failures"] <= pivot["max_nfev_failures"]
            ),
            "hybrid_median_solver_evaluations_not_over_20pct_above_global_pivot": (
                hybrid["median_solver_evaluations_all_attempts"] is not None
                and pivot["median_solver_evaluations_all_attempts"] is not None
                and hybrid["median_solver_evaluations_all_attempts"]
                <= 1.2 * pivot["median_solver_evaluations_all_attempts"]
            ),
            "hybrid_median_force_point_error_not_above_global_pivot": (
                hybrid["median_valid_force_point_error_lattice_units"] is not None
                and pivot["median_valid_force_point_error_lattice_units"] is not None
                and hybrid["median_valid_force_point_error_lattice_units"]
                <= pivot["median_valid_force_point_error_lattice_units"]
            ),
        })
    all_checks = all(all(value for key, value in row.items() if key != "stratum")
                     for row in checks)
    return {
        "planned_panels": len(panel_rows),
        "planned_fits": len(fit_rows),
        "by_method": by_method,
        "by_stratum": by_stratum,
        "hybrid_followup_gate": {
            "checks_by_stratum": checks,
            "status": "ADVANCE_ONLY_TO_INDEPENDENT_OPEN_CALIBRATION_DESIGN"
            if all_checks else "STOP_HYBRID_PROMOTION_KEEP_AS_CONDITIONAL_FALLBACK",
            "note": "This gate is a small synthetic implementation screen, not calibration or a physical estimator decision.",
        },
        "panel_initializers": {
            "planned": len(panel_rows),
            "valid": sum(row["initializer_all_radii_valid"] for row in panel_rows),
            "failed_or_abstained": sum(not row["initializer_all_radii_valid"] for row in panel_rows),
        },
        "scope": "open synthetic CPU-only paired screen; not physical coverage or contamination evidence",
        "physical_score": None,
        "certified": False,
    }


def _readme(path: Path, protocol: dict[str, Any], summary: dict[str, Any]) -> None:
    rows = [
        "# Wilson F-lane stratified phase-chart boundary screen",
        "",
        "**结论边界：**这是新生成的 open synthetic CPU 数值诊断，不是物理覆盖率、生产污染界或力的不确定度认证。所有拟合计划数、成功、失败、弃权和达到 `max_nfev` 的次数均按原始分母保留。",
        "",
        "![分层完成率、Nt=32 初始化 overlap 与 solver cost](hybrid_stratified_comparison.png)",
        "",
        "## 冻结的生成方案与计算流程",
        "",
        "文字流程：`协议/门限先落盘 -> 3 个 overlap 真值 × 2 个 excited-state spacing × 4 个配对 fresh seeds -> 每 panel 96 个 AR(1) blocks -> raw matrices/manifest/lane contract 哈希捕获 -> 每个 R 单独做 Nt=32 三静态态初始化 -> fixed op0 / global pivot / hybrid 三 chart × 同三起点 -> 216 个全有限 Nt 拟合 -> 保存每一行状态、代价、条件数与点误差 -> 完整分母汇总和图`。",
        "",
        "目标 transition 为 `R=2, m=0, n=2, operator=0`。其真值 `|Z0|` 分别为 `0`、`e^-13=%.6g`（低于固定 chart 下界 `e^-12=%.6g`）及 `e^-11=%.6g`（高于下界）。同一 transition 的 operator 1/2 overlap 保持原 toy 非零值，作为独立的相位参照。能隙对照为原 toy 的 `E2-E1=%.3f` 与压缩到 `0.12`；只调整目标 R 的激发态，基态能量和目标基态力差保持不变。" % (
            math.exp(-13.0), math.exp(LOG_BOUND), math.exp(-11.0),
            protocol["nominal_target_gap"],
        ),
        "",
        f"每个种子 ID `{SEEDS[0]}…{SEEDS[-1]}` 在六个 stratum 中复用标准化随机 innovations，因此比较是配对模拟；不同 strata 不是独立重复。每 panel 内有序 blocks 使用 AR(1) `rho={AR1_RHO}`，每个矩阵的相对噪声为 `{RELATIVE_NOISE}`，拟合沿用既有 regularized mean-covariance 目标、三组 starts、TRF analytic chart Jacobian、`max_nfev={MAX_NFEV}` 和成功/有限值/秩 `67/67` 判据。由于 DGP 有 AR(1) 相关，协方差估计的有限样本解释不作 iid 声明；这里只比较同一面板的 chart 数值完成情况。",
        "",
        "## 逐分层结果",
        "",
        "| Stratum | Chart | Planned | Valid | Failed | Abstained | Max-nfev failure | Median solver evals | Median valid condition | Median valid force point error |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for item in protocol["strata"]:
        name = item["stratum"]
        for method in METHODS:
            metric = summary["by_stratum"][name][method]
            counts = metric["counts"]
            def fmt(value: Any) -> str:
                return "n/a" if value is None else f"{float(value):.5g}"
            rows.append(
                f"| {name} | {METHOD_LABELS[method]} | {counts['planned']} | {counts['valid']} | "
                f"{counts['failed']} | {counts['abstained']} | {metric['max_nfev_failures']} | "
                f"{fmt(metric['median_solver_evaluations_all_attempts'])} | "
                f"{fmt(metric['median_valid_condition_number'])} | "
                f"{fmt(metric['median_valid_force_point_error_lattice_units'])} |"
            )
    gate = summary["hybrid_followup_gate"]
    rows += [
        "",
        f"**预先写定的筛查门：{gate['status']}。** Hybrid 需在每个分层都不低于 global pivot 的有效完成数、max-nfev 失败数不更多、median 总求解评估数不高 20% 以上，并且有效拟合的 median 绝对点误差不更大，才值得推进到一套独立 open calibration 设计。该门仅决定是否再做方法学试验；四个配对 seeds 不足以支持图表总体排序。误差列使用生成器真值作描述性诊断，不是标准误或显著性检验。",
        "",
        "## 解释与限制",
        "",
        "首先检查 `panel_summary.csv` 中初始化器实际估出的 `|Z0|`：truth 在 `e^-12` 一侧并不保证有限噪声初始化也落在相同一侧。`fit_results.csv` 保留每个计划的 chart × panel × start，不能只比较成功子集。每 panel 的原始矩阵、manifest 和 lane contract 存于 `source_package/`，并由 `artifact_hashes.json` 验证。",
        "",
        "即便 hybrid 筛查门通过，也只表示可设计独立 open calibration；不会升级为 primary physical estimator。此 toy 不给 production overlap-floor、独立块/链来源、有限温或混合污染上界、正力 reference、C-lane 有限-T Creutz 推断、F-lane 基态力物理不确定度、review 或授权证明。Wilson C/F 继续分轨：`NOT_READY/UNCERTIFIED`，F=`GROUND_STATE_FORCE_UNCERTIFIED`，`physical_score=null`，sealed inputs closed；未读取生产数据、未用 GPU/QUDA。",
        "",
    ]
    path.write_text("\n".join(rows), encoding="utf-8")


def refresh_existing_report(output: str | Path = DEFAULT_OUT) -> None:
    """Regenerate presentation files from saved rows without rerunning fits."""
    out = Path(output)
    protocol = json.loads((out / "protocol.json").read_text(encoding="utf-8"))
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    with (out / "panel_summary.csv").open(newline="", encoding="utf-8") as stream:
        panel_rows = list(csv.DictReader(stream))
    for row in panel_rows:
        row["seed"] = int(row["seed"])
        row["initializer_target_operator0_abs"] = float(row["initializer_target_operator0_abs"])
    with (out / "fit_results.csv").open(newline="", encoding="utf-8") as stream:
        fit_rows = list(csv.DictReader(stream))
    for row in fit_rows:
        row["valid"] = row["valid"] == "True"
        row["seed"] = int(row["seed"])
        for name in ("solver_evaluations", "condition_number", "force_point_error_lattice_units"):
            value = row.get(name)
            row[name] = None if value in (None, "", "None") else float(value)
    _plot(out / "hybrid_stratified_comparison.png", protocol["strata"], panel_rows, fit_rows)
    _readme(out / "README.md", protocol, summary)
    source_modules = {
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_stratified_screen.py": Path(__file__).resolve(),
        "tasks/wilson_loop/f_lane_absolute_force_bootstrap_diagnostic.py": Path(snapshot_writer.__file__),
        "tasks/wilson_loop/f_lane_finite_nt_trace_diagnostic.py": Path(toy.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_exact_zero_screen.py": Path(exact_zero.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_fit_comparison.py": Path(fit_comparison.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_screen.py": Path(hybrid_chart.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_initializer_screen.py": Path(initializer_screen.__file__),
        "tasks/wilson_loop/f_lane_joint_spectral_gls_diagnostic.py": Path(initializer_impl.__file__),
        "tasks/wilson_loop/f_lane_three_static_pivot_chart.py": Path(pivot_chart.__file__),
        "tasks/wilson_loop/f_lane_three_static_two_vacuum_candidate.py": Path(current.__file__),
        "tasks/wilson_loop/f_lane_two_sector_fit_candidate.py": Path(two_state.__file__),
        "tasks/wilson_loop/f_lane_two_sector_omitted_coverage_diagnostic.py": Path(noise_source.__file__),
        "core/source_integrity.py": Path(source_integrity.__file__),
        "tasks/wilson_loop/lane_contract_v2.json": TASK_DIR / "lane_contract_v2.json",
    }
    source_hashes = {name: _sha_file(path) for name, path in source_modules.items()}
    _write_json(out / "source_hashes.json", source_hashes)
    artifact_hashes = {
        path.relative_to(out).as_posix(): _sha_file(path)
        for path in sorted(out.rglob("*"))
        if path.is_file() and path.name not in {"artifact_hashes.json", "source_hashes.json"}
    }
    _write_json(out / "artifact_hashes.json", artifact_hashes)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    fit_comparison.MAX_NFEV = MAX_NFEV
    strata = _strata()
    nominal_gap = next(row["target_excited_state_gap"] for row in strata
                       if row["spectrum_key"] == "nominal_spacing")
    protocol = {
        "schema": "wilson-f-nt32-hybrid-stratified-screen-v1",
        "classification": "paired fresh synthetic CPU method feasibility screen; no coverage claim",
        "strata": strata,
        "seed_ids": list(SEEDS),
        "seed_pairing": "same standardized innovations across overlap and spectrum strata for each seed",
        "nominal_target_gap": nominal_gap,
        "blocks_per_panel": N_BLOCKS,
        "within_panel_ar1_rho": AR1_RHO,
        "relative_noise_per_matrix": RELATIVE_NOISE,
        "panel_axes": {"Nt": list(two_state.NT_VALUES), "R": list(two_state.R_VALUES),
                       "T": list(two_state.T_VALUES), "operators": 3},
        "target_transition": {"R": two_state.R_VALUES[exact_zero.ZERO_TRANSITION[0]],
                              "vacuum_state": exact_zero.ZERO_TRANSITION[1],
                              "static_state": exact_zero.ZERO_TRANSITION[2],
                              "operator_index": 0},
        "independent_phase_anchors": "target transition operators 1 and 2 retain the original nonzero toy amplitudes",
        "initializer": "matched Nt=32 per-R three-static-state GLS; reads only each captured panel",
        "charts": {
            "fixed_operator0": "operator 0 is the positive-real phase anchor for every transition",
            "largest_component_pivot": "largest-magnitude operator is the positive-real phase anchor per transition",
            "adaptive_hybrid": "keep op0 when initialized log|Z0| >= -12; otherwise use the largest component; map is fixed during each fit",
        },
        "starts_epsilon_excited_scale": [list(start) for start in STARTS],
        "solver": f"TRF analytic chart Jacobian, x_scale=jac, max_nfev={MAX_NFEV}, ftol=xtol=gtol={TOLERANCE}",
        "fit_covariance": "existing regularized covariance of the block mean; same panel objective for all charts",
        "validity": "optimizer success, finite coordinates/residual, numerical Jacobian rank 67/67",
        "complete_denominators": {
            "strata": len(strata), "seeds_per_stratum": len(SEEDS),
            "starts_per_panel": len(STARTS), "charts_per_start": len(METHODS),
            "planned_fits": len(strata) * len(SEEDS) * len(STARTS) * len(METHODS),
        },
        "hybrid_followup_gate": "in every stratum hybrid valid count >= global pivot, max_nfev failures <= global pivot, median solver evaluations <= 1.2x global pivot, and median absolute force point error <= global pivot; passing only advances to an independent open calibration design",
        "not_claimed": ["physical coverage", "production estimator ranking", "independent physical blocks", "thermal/mixed contamination bounds", "absolute force uncertainty", "physical score"],
        "physical_score": None,
        "certified": False,
    }
    _write_json(out / "protocol.json", protocol)
    _write_json(out / "dgp_design.json", {
        "schema": "wilson-f-chart-stratified-dgp-design-v1",
        "protocol_sha256": _sha_file(out / "protocol.json"),
        "stratum_truths": [{key: item[key] for key in (
            "stratum", "overlap_key", "target_overlap_abs", "target_excited_state_gap",
            "spectrum_key",
        )} for item in strata],
        "standardized_innovations": "NumPy default_rng(seed), Hermitian complex matrix noise, paired by seed across strata",
        "correlated_blocks": f"stationary AR(1) recurrence with rho={AR1_RHO}; does not imply independent block evidence",
        "force_truth": "static ground-state E(R=3)-E(R=2); unchanged by excited-state spacing perturbation",
        "physical_score": None, "certified": False,
    })
    _write_json(out / "execution_status.json", {
        "schema": "wilson-f-chart-stratified-execution-v1", "status": "RUNNING",
        "planned_panels": len(strata) * len(SEEDS), "completed_panels": 0,
        "planned_fits": len(strata) * len(SEEDS) * len(STARTS) * len(METHODS),
        "completed_fits": 0, "error": None,
    })
    progress = out / "execution_progress.jsonl"
    progress.write_text("", encoding="utf-8")

    panel_rows: list[dict[str, Any]] = []
    initializer_rows: list[dict[str, Any]] = []
    fit_rows: list[dict[str, Any]] = []
    capture_rows: list[dict[str, Any]] = []
    dgp_rows: list[dict[str, Any]] = []
    contract_bytes = (TASK_DIR / "lane_contract_v2.json").read_bytes()
    truth_force = float(toy.STATIC_ENERGIES[3][0] - toy.STATIC_ENERGIES[2][0])
    started = time.perf_counter()
    try:
        panel_index = 0
        for stratum in strata:
            for seed in SEEDS:
                panel_id = f"{stratum['stratum']}_seed_{seed}"
                matrices, dgp = _generate_panel(stratum, seed)
                panel_dir = out / "source_package" / panel_id
                snapshot, hashes = snapshot_writer._snapshot_from_matrices(
                    panel_dir, matrices, contract_bytes,
                    f"F-synthetic-open-f-chart-screen-{stratum['overlap_key']}-{stratum['spectrum_key']}-{seed}",
                )
                manifest, captured = two_state._validate_raw_snapshot(
                    snapshot, manifest_name="manifest", matrix_name="raw_matrices",
                    contract_name="lane_contract",
                )
                if not np.array_equal(matrices, captured):
                    raise ValueError(f"captured matrices differ from generated panel {panel_id}")
                capture_rows.extend({
                    "panel_id": panel_id, "source_name": name,
                    "status": entry["status"],
                    "expected_sha256": entry["expected_sha256"],
                    "observed_sha256": entry["observed_sha256"],
                } for name, entry in snapshot.capture_entries.items())
                dgp_rows.append({**dgp, "split_id": manifest["split_id"],
                                 "raw_matrices_sha256": hashes["raw_matrices"]})

                static_guesses, overlap_guesses, receipts = initializer_screen._fit_nt32_initializer(captured)
                initializer_rows.extend({"panel_id": panel_id, "seed": seed,
                                         "stratum": stratum["stratum"], **receipt}
                                        for receipt in receipts)
                init_valid = static_guesses is not None and overlap_guesses is not None
                target_init = float(abs(overlap_guesses[0][2, 0])) if init_valid else None
                panel_rows.append({
                    "panel_id": panel_id, "panel_index": panel_index,
                    "stratum": stratum["stratum"], "overlap_key": stratum["overlap_key"],
                    "spectrum_key": stratum["spectrum_key"], "seed": seed,
                    "target_truth_abs": dgp["target_overlap_operator0_abs"],
                    "target_truth_log_abs": (
                        None if dgp["target_overlap_operator0_abs"] == 0.0
                        else math.log(dgp["target_overlap_operator0_abs"])
                    ),
                    "target_gap_truth": stratum["target_excited_state_gap"],
                    "initializer_target_operator0_abs": target_init,
                    "initializer_all_radii_valid": init_valid,
                    "source_matrix_sha256": hashes["raw_matrices"],
                    "phase_anchor_operator1_abs": dgp["phase_anchor_operator1_abs"],
                    "phase_anchor_operator2_abs": dgp["phase_anchor_operator2_abs"],
                })
                blocks = two_state._observed_vectors(captured)
                mean = blocks.mean(axis=0)
                covariance, covariance_summary = two_state._regularized_mean_covariance(blocks)
                covariance_cholesky = cholesky(covariance, lower=True, check_finite=True)
                lower, upper = fit_comparison._bounds()
                hybrid_switch_counts: dict[int, int | None] = {}
                for start_index, (epsilon_start, excited_scale) in enumerate(STARTS):
                    if init_valid:
                        fixed = current._initial_parameters(
                            static_guesses, overlap_guesses, epsilon_start, excited_scale,
                        )
                        global_start, global_map = pivot_chart.encode_current_parameters(fixed)
                        hybrid_start, hybrid_map, details = hybrid_chart.encode_hybrid_chart(fixed)
                        pivot_model_difference = float(np.max(np.abs(
                            current._model_vectors(fixed)
                            - pivot_chart.model_vectors(global_start, global_map)
                        )))
                        if max(details["model_max_abs_difference"], pivot_model_difference) > 2e-12:
                            raise ValueError(f"chart re-encoding changed the model for {panel_id}")
                        hybrid_switch_counts[start_index] = details["alternate_pivot_count"]
                        starts = {
                            "fixed_operator0": (fixed, None),
                            "largest_component_pivot": (global_start, global_map),
                            "adaptive_hybrid": (hybrid_start, hybrid_map),
                        }
                    else:
                        starts = {method: (None, None) for method in METHODS}
                        hybrid_switch_counts[start_index] = None
                    for method in METHODS:
                        initial, pivot_map = starts[method]
                        if initial is None:
                            result = fit_comparison._start_abstention(
                                "ABSTAIN_NT32_INITIALIZER_FAILED",
                                "one or more per-R initializer fits failed",
                            )
                        else:
                            result = fit_comparison._run_one(
                                method, initial, pivot_map, mean, covariance_cholesky,
                                lower, upper,
                            )
                        force = result.get("force")
                        row = {
                            "panel_id": panel_id, "panel_index": panel_index,
                            "stratum": stratum["stratum"], "overlap_key": stratum["overlap_key"],
                            "spectrum_key": stratum["spectrum_key"], "seed": seed,
                            "start_index": start_index, "epsilon_start": epsilon_start,
                            "excited_overlap_scale_start": excited_scale,
                            "method": method,
                            "initializer_target_operator0_abs": target_init,
                            "truth_target_operator0_abs": dgp["target_overlap_operator0_abs"],
                            "truth_force_lattice_units": truth_force,
                            "force_point_error_lattice_units": (
                                abs(float(force) - truth_force) if force is not None else None
                            ),
                            "hybrid_alternate_pivot_count": hybrid_switch_counts[start_index],
                            "covariance_diagnostics": json.dumps(covariance_summary, sort_keys=True),
                            **result,
                        }
                        fit_rows.append(row)
                        with progress.open("a", encoding="utf-8") as stream:
                            stream.write(json.dumps({
                                "completed_fits": len(fit_rows),
                                "planned_fits": protocol["complete_denominators"]["planned_fits"],
                                "panel_id": panel_id, "start_index": start_index,
                                "method": method, "status": result["status"],
                            }, sort_keys=True) + "\n")
                        _write_json(out / "execution_status.json", {
                            "schema": "wilson-f-chart-stratified-execution-v1",
                            "status": "RUNNING", "planned_panels": len(strata) * len(SEEDS),
                            "completed_panels": panel_index,
                            "planned_fits": len(strata) * len(SEEDS) * len(STARTS) * len(METHODS),
                            "completed_fits": len(fit_rows), "error": None,
                        })
                panel_index += 1
                _write_csv(out / "panel_summary.csv", panel_rows)
                _write_csv(out / "initializer_results.csv", initializer_rows)
                _write_csv(out / "fit_results.csv", fit_rows)
                _write_csv(out / "source_capture.csv", capture_rows)
                _write_json(out / "dgp_panel_receipts.json", {"panels": dgp_rows})

        expected = len(strata) * len(SEEDS) * len(STARTS) * len(METHODS)
        if len(fit_rows) != expected or len(panel_rows) != len(strata) * len(SEEDS):
            raise ValueError(f"incomplete planned denominator: fits={len(fit_rows)}/{expected}")
        summary = _summary(strata, panel_rows, fit_rows)
        summary["elapsed_seconds"] = time.perf_counter() - started
        _write_json(out / "summary.json", summary)
        _plot(out / "hybrid_stratified_comparison.png", strata, panel_rows, fit_rows)
        _readme(out / "README.md", protocol, summary)
        _write_json(out / "execution_status.json", {
            "schema": "wilson-f-chart-stratified-execution-v1", "status": "COMPLETED",
            "planned_panels": len(strata) * len(SEEDS),
            "completed_panels": len(panel_rows), "planned_fits": expected,
            "completed_fits": len(fit_rows), "elapsed_seconds": summary["elapsed_seconds"],
            "error": None,
        })
    except BaseException as exc:
        _write_json(out / "execution_status.json", {
            "schema": "wilson-f-chart-stratified-execution-v1", "status": "FAILED_OR_INTERRUPTED",
            "planned_panels": len(strata) * len(SEEDS),
            "completed_panels": len(panel_rows),
            "planned_fits": len(strata) * len(SEEDS) * len(STARTS) * len(METHODS),
            "completed_fits": len(fit_rows),
            "error": f"{type(exc).__name__}: {exc}",
        })
        raise

    source_modules = {
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_stratified_screen.py": Path(__file__).resolve(),
        "tasks/wilson_loop/f_lane_absolute_force_bootstrap_diagnostic.py": Path(snapshot_writer.__file__),
        "tasks/wilson_loop/f_lane_finite_nt_trace_diagnostic.py": Path(toy.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_exact_zero_screen.py": Path(exact_zero.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_fit_comparison.py": Path(fit_comparison.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_hybrid_screen.py": Path(hybrid_chart.__file__),
        "tasks/wilson_loop/f_lane_pivot_chart_nt32_initializer_screen.py": Path(initializer_screen.__file__),
        "tasks/wilson_loop/f_lane_joint_spectral_gls_diagnostic.py": Path(initializer_impl.__file__),
        "tasks/wilson_loop/f_lane_three_static_pivot_chart.py": Path(pivot_chart.__file__),
        "tasks/wilson_loop/f_lane_three_static_two_vacuum_candidate.py": Path(current.__file__),
        "tasks/wilson_loop/f_lane_two_sector_fit_candidate.py": Path(two_state.__file__),
        "tasks/wilson_loop/f_lane_two_sector_omitted_coverage_diagnostic.py": Path(noise_source.__file__),
        "core/source_integrity.py": Path(source_integrity.__file__),
        "tasks/wilson_loop/lane_contract_v2.json": TASK_DIR / "lane_contract_v2.json",
    }
    source_hashes = {name: _sha_file(path) for name, path in source_modules.items()}
    _write_json(out / "source_hashes.json", source_hashes)
    artifact_hashes = {
        path.relative_to(out).as_posix(): _sha_file(path)
        for path in sorted(out.rglob("*"))
        if path.is_file() and path.name not in {"artifact_hashes.json", "source_hashes.json"}
    }
    _write_json(out / "artifact_hashes.json", artifact_hashes)
    if any(_sha_file(out / name) != digest for name, digest in artifact_hashes.items()):
        raise ValueError("artifact checksum verification failed")
    if any(_sha_file(source_modules[name]) != digest for name, digest in source_hashes.items()):
        raise ValueError("source checksum verification failed")
    return json.loads((out / "summary.json").read_text(encoding="utf-8"))


if __name__ == "__main__":
    result = build()
    print(json.dumps(result, indent=2, sort_keys=True))
