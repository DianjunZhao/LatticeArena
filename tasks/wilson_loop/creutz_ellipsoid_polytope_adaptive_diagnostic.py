"""Synthetic CPU diagnostic for adaptive exact Creutz support refinement."""
from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tasks.wilson_loop.creutz_ground_state_bridge import (
    exact_ellipsoid_creutz_stencil_extrema,
    exact_ellipsoid_polytope_creutz_stencil_extrema,
    refine_ellipsoid_polytope_creutz_stencil_extrema,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/wilson_loop/creutz_ellipsoid_polytope_20261204_v3"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _float_fraction(text: str) -> float:
    return float(Fraction(text))


def run(output: Path = DEFAULT_OUT) -> dict[str, Any]:
    output.mkdir(parents=True, exist_ok=False)
    shape = [[Fraction(1, 10_000) if row == column else Fraction(0)
              for column in range(4)] for row in range(4)]
    center = [Fraction(0)] * 4
    objective = [Fraction(1), Fraction(-1), Fraction(-1), Fraction(1)]
    common_mode = [Fraction(1)] * 4
    slab = {
        "coefficients": common_mode,
        "lower": Fraction(3, 200),
        "upper": Fraction(3, 200),
    }
    box = [[Fraction(-3, 100), Fraction(3, 100)] for _ in range(4)]
    initial_directions = [
        objective,
        [common_mode[index] + objective[index] for index in range(4)],
        [common_mode[index] - objective[index] for index in range(4)],
    ]
    witness = [Fraction(3, 800)] * 4

    ellipsoid = exact_ellipsoid_creutz_stencil_extrema(center, shape)
    baseline = exact_ellipsoid_polytope_creutz_stencil_extrema(
        center, shape, box, constraints=[slab],
        support_directions=initial_directions, feasibility_witness=witness,
    )
    rational_lambdas = [Fraction(7, 8), Fraction(8, 9), Fraction(22, 25)]
    manual_directions = list(initial_directions)
    for coefficient in rational_lambdas:
        manual_directions.extend([
            [common_mode[index] + coefficient * objective[index]
             for index in range(4)],
            [common_mode[index] - coefficient * objective[index]
             for index in range(4)],
        ])
    manual = exact_ellipsoid_polytope_creutz_stencil_extrema(
        center, shape, box, constraints=[slab],
        support_directions=manual_directions, feasibility_witness=witness,
    )
    adaptive = refine_ellipsoid_polytope_creutz_stencil_extrema(
        center, shape, box, constraints=[slab],
        support_directions=initial_directions, feasibility_witness=witness,
        max_rounds=5, gap_tolerance="1/100000000", line_search_bits=96,
    )

    analytic_radius = math.sqrt(7.0) / 200.0
    analytic_interval = [-analytic_radius, analytic_radius]
    baseline_interval = baseline["outward_float_interval"]
    manual_interval = manual["outward_float_interval"]
    adaptive_interval = adaptive["outward_float_interval"]

    def endpoint_excess(interval: list[float]) -> float:
        return max(abs(interval[0]), abs(interval[1])) - analytic_radius

    baseline_excess = endpoint_excess(baseline_interval)
    manual_excess = endpoint_excess(manual_interval)
    adaptive_excess = endpoint_excess(adaptive_interval)
    if min(baseline_excess, manual_excess, adaptive_excess) <= 0:
        raise ArithmeticError("outward rational intervals must enclose the analytic reference")

    round_basis = [row["basis_combinations_examined"]
                   for row in adaptive["adaptive_refinement"]["rounds"]]
    round_excess = [
        max(
            abs(_float_fraction(row["outer_interval_exact"][0])),
            abs(_float_fraction(row["outer_interval_exact"][1])),
        ) - analytic_radius
        for row in adaptive["adaptive_refinement"]["rounds"]
    ]
    round_gaps = [
        max(_float_fraction(row["lower_gap_exact"]),
            _float_fraction(row["upper_gap_exact"]))
        for row in adaptive["adaptive_refinement"]["rounds"]
    ]
    if any(value <= 0 for value in round_excess):
        raise ArithmeticError("all plotted outward endpoint excesses must be positive")

    plotted_intervals = [
        ("Ellipsoid-only support", ellipsoid["ellipsoid_outer_interval_float"], "#2563eb"),
        ("Fixed cuts: 3 directions", baseline_interval, "#059669"),
        ("Hand-picked cuts: 9 directions", manual_interval, "#d97706"),
        ("Adaptive cuts: 7 directions", adaptive_interval, "#7c3aed"),
        ("Closed-form intersection", analytic_interval, "#111827"),
    ]
    figure, (interval_ax, trace_ax) = plt.subplots(
        1, 2, figsize=(14.0, 5.4), constrained_layout=True,
        gridspec_kw={"width_ratios": [1.25, 1.35]},
    )
    for index, (label, interval, color) in enumerate(plotted_intervals):
        interval_ax.plot(interval, [index, index], color=color, linewidth=8,
                         solid_capstyle="round", alpha=0.9)
        interval_ax.plot(interval, [index, index], "|", color="white",
                         markersize=13, markeredgewidth=2)
        interval_ax.text(
            1.015, index,
            f"±{max(abs(interval[0]), abs(interval[1])):.9f}",
            transform=interval_ax.get_yaxis_transform(), ha="left", va="center",
            fontsize=8, color=color, clip_on=False,
        )
    interval_ax.axvline(0, color="#374151", linewidth=1, alpha=0.6)
    interval_ax.set_yticks(range(len(plotted_intervals)),
                           [item[0] for item in plotted_intervals])
    interval_ax.invert_yaxis()
    interval_ax.set_xlim(-0.0205, 0.0205)
    interval_ax.set_xlabel("signed Creutz projection  c·δ")
    interval_ax.set_title("All intervals are outward enclosures")
    interval_ax.grid(axis="x", alpha=0.22)

    trace_ax.plot(round_basis, round_excess, "o-", color="#7c3aed",
                  linewidth=2, label="Outer endpoint excess")
    trace_ax.plot(round_basis, round_gaps, "s--", color="#0f766e",
                  linewidth=1.8, label="Largest inner-to-outer gap")
    trace_ax.scatter(
        [baseline["basis_combinations_examined"], manual["basis_combinations_examined"]],
        [baseline_excess, manual_excess],
        marker="D", color=["#059669", "#d97706"], s=58, zorder=4,
        label="Fixed-direction comparators",
    )
    trace_ax.set_xscale("log")
    trace_ax.set_yscale("log")
    trace_ax.set_xlabel("exact active-set basis combinations (cost proxy)")
    trace_ax.set_ylabel("distance in signed-stencil units")
    trace_ax.set_title("Adaptive centroid cuts converge on this fixture")
    trace_ax.grid(alpha=0.22, which="both")
    trace_ax.legend(fontsize=8, loc="best")
    figure_path = output / "adaptive_support_refinement.png"
    figure.savefig(figure_path, dpi=180)
    plt.close(figure)

    exact_lower, exact_upper = map(Fraction, adaptive["exact_interval_text"])
    analytic_radius_squared = Fraction(7, 40_000)
    exact_reference_contained = (
        exact_lower < 0 < exact_upper
        and exact_lower * exact_lower >= analytic_radius_squared
        and exact_upper * exact_upper >= analytic_radius_squared
    )
    if not exact_reference_contained:
        raise ArithmeticError("adaptive outward interval failed the exact algebraic check")

    comparison = {
        "baseline_endpoint_excess_float": baseline_excess,
        "manual_nine_direction_endpoint_excess_float": manual_excess,
        "adaptive_endpoint_excess_float": adaptive_excess,
        "adaptive_tightening_vs_baseline": baseline_excess / adaptive_excess,
        "adaptive_tightening_vs_manual_nine_direction": manual_excess / adaptive_excess,
        "baseline_basis_combinations": baseline["basis_combinations_examined"],
        "manual_nine_direction_basis_combinations": manual["basis_combinations_examined"],
        "adaptive_basis_combinations": adaptive["basis_combinations_examined"],
        "adaptive_support_direction_count": (
            adaptive["adaptive_refinement"]["support_direction_count_final"]
        ),
        "adaptive_status": adaptive["adaptive_refinement"]["status"],
    }
    summary: dict[str, Any] = {
        "schema": "wilson-creutz-adaptive-ellipsoid-polytope-diagnostic-v1",
        "status": "CONDITIONAL_NOT_CERTIFIED",
        "physical_score": None,
        "uses_production_or_sealed_data": False,
        "shape_matrix_semantics": "Q is the ellipsoid shape matrix, not a covariance",
        "fixture": {
            "shape_matrix_exact": [[str(value) for value in row] for row in shape],
            "center_exact": [str(value) for value in center],
            "delta_box_exact": [[str(lo), str(hi)] for lo, hi in box],
            "affine_slab_exact": {
                "coefficients": [str(value) for value in common_mode],
                "lower": str(slab["lower"]), "upper": str(slab["upper"]),
            },
            "objective_exact": [str(value) for value in objective],
            "feasibility_witness_exact": [str(value) for value in witness],
        },
        "analytic_reference": {
            "formula": "[-sqrt(7)/200, +sqrt(7)/200]",
            "interval_float": analytic_interval,
            "exact_fraction_containment_checked_by_squaring": exact_reference_contained,
        },
        "initial_support_directions_exact": [[str(value) for value in row]
                                              for row in initial_directions],
        "manual_nine_direction_lambdas_exact": [str(value) for value in rational_lambdas],
        "baseline_result": baseline,
        "manual_nine_direction_result": manual,
        "adaptive_result": adaptive,
        "adaptive_round_trace": {
            "basis_combinations": round_basis,
            "outer_endpoint_excess_float": round_excess,
            "maximum_inner_to_outer_gap_float": round_gaps,
            "objective_face_vertex_counts": [
                row["objective_face_vertex_count"]
                for row in adaptive["adaptive_refinement"]["rounds"]
            ],
        },
        "comparison": comparison,
        "text_flow": (
            "synthetic exact Q and delta box -> exact affine slab -> fixed-direction "
            "outer LP -> enumerate all vertices on each objective face -> form exact "
            "face centroid -> add rational Q^-1(x-mu) or null-space support cuts "
            "with outward sqrt brackets -> exact LP and witness-to-centroid bisection "
            "-> report outer/inner gap and basis cost -> source and coverage gates remain external"
        ),
        "source_sha256": {
            "creutz_ground_state_bridge.py": _sha256(
                ROOT / "tasks/wilson_loop/creutz_ground_state_bridge.py"),
            "test_wilson_creutz_ground_state_bridge.py": _sha256(
                ROOT / "tests/test_wilson_creutz_ground_state_bridge.py"),
            "creutz_ellipsoid_polytope_adaptive_diagnostic.py": _sha256(Path(__file__)),
        },
    }
    (output / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    (output / "README.md").write_text(
        "# Adaptive exact support cuts for the finite-T Creutz stencil\n\n"
        "本报告是 deterministic CPU-only 合成几何诊断，不读取 Wilson loop、生产 source "
        "package 或 sealed data。它只验证给定有理几何输入下的外包络算法与成本；C 仍是有限-T "
        "Creutz lane，F 仍是独立的基态静态力 lane，两者保持 `NOT_READY/UNCERTIFIED`，"
        "`physical_score=null`。\n\n"
        "夹具固定 `Q=I/10000`（shape matrix，不是 covariance）、`δ∈[-3/100,3/100]^4`、"
        "`sum(δ)=3/200` 以及 exact feasible witness `(3/800,...,3/800)`。signed stencil 为 "
        "`c=(+1,−1,−1,+1)`。闭式交集参考是 `[-sqrt(7)/200,+sqrt(7)/200]`；实现用有理端点"
        "平方与 `7/40000` 比较，精确验证参考区间包含于最终 outer interval。\n\n"
        "自适应轮次从固定三方向 `{c,a+c,a−c}` 开始，枚举当前 exact outer polytope 在最小/最大"
        "目标值上的所有顶点，再计算每个极值面的有理质心。若质心在椭球外，对正定/在 range 的点用 "
        "`Q⁻¹(δ−μ)` 生成严格分离方向；若点在奇异 `Q` 的 range 外，则从精确 null space 找到零椭球"
        "支持半径的分离方向。每个 cut 用 `isqrt` dyadic upper bracket 包住 `sqrt(vᵀQv)`，因此"
        "继续是 outward halfspace。若有 exact feasible witness，则沿 witness 到质心作有理二分，只保留"
        "精确检查过的椭球内点，形成 inner objective bound。\n\n"
        f"在本夹具上，adaptive 在 {adaptive['adaptive_refinement']['rounds_used']} 次 exact LP solve 后"
        f"以 {adaptive['adaptive_refinement']['support_direction_count_final']} 个方向达到 gap tolerance；"
        f"最终最大 inner/outer gap 为 {round_gaps[-1]:.3g}。active-set basis 数为 "
        f"{adaptive['basis_combinations_examined']:,}，相比固定三方向的 "
        f"{baseline['basis_combinations_examined']:,} 和手选九方向的 "
        f"{manual['basis_combinations_examined']:,}。端点余量相对三方向基线缩小约 "
        f"{comparison['adaptive_tightening_vs_baseline']:.3g} 倍。图右的 basis 组合数是确定性"
        "算术工作量 proxy，不是 wall-clock benchmark。\n\n"
        "![自适应 support cuts 的区间、迭代 gap 与枚举成本](adaptive_support_refinement.png)\n\n"
        "数据流：`合成 Q/box/slab/witness -> exact objective-face vertices -> face centroid -> "
        "有理外切 + exact witness line search -> exact outer/inner intervals 与枚举成本 -> "
        "source/coverage gate 外置`。这一收紧只适用于该合成几何，不能推出生产 contamination、"
        "source identity、joint coverage、direction coverage 或物理力误差；真实 producer 仍须绑定不可变"
        "source 与 normalization、四格排序、shape/covariance 语义、同时覆盖/alpha ledger 及独立审阅。\n",
        encoding="utf-8",
    )
    artifacts = [output / "README.md", output / "summary.json", figure_path]
    (output / "artifact_hashes.json").write_text(
        json.dumps({path.name: _sha256(path) for path in artifacts},
                   indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
