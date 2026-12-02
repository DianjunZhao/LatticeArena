"""Synthetic diagnostic for exact x-cell subdivision of complex q proofs."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tasks.wilson_loop.f_lane_matrix_rational_dual import (
    verify_complex_matrix_rational_dual,
    verify_complex_matrix_rational_dual_subdivided,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/wilson_loop/f_lane_complex_matrix_subdivision_20261203_v1"
SOURCE_PATHS = (
    "tasks/wilson_loop/f_lane_matrix_rational_dual.py",
    "tasks/wilson_loop/f_lane_complex_matrix_rational_dual_subdivision_diagnostic.py",
    "tests/test_wilson_f_lane_complex_matrix_rational_dual_subdivision.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _fraction_text(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _complex_matrix(matrix):
    return [[{"re": value, "im": "0"} for value in row] for row in matrix]


def _fixture():
    zero = [["0" for _ in range(3)] for _ in range(3)]
    identity = [["1" if i == j else "0" for j in range(3)] for i in range(3)]
    m2 = [row[:] for row in zero]
    m2[0][0] = "1"
    moments = [_complex_matrix(identity), _complex_matrix(zero), _complex_matrix(m2), _complex_matrix(zero)]
    vector = [Fraction(0) for _ in range(6)]
    vector[0], vector[3] = Fraction(1, 2), Fraction(-1)
    z_b = [[{"re": _fraction_text(vector[i] * vector[j]), "im": "0"}
            for j in range(6)] for i in range(6)]
    z_c = [[{"re": "0", "im": "0"} for _ in range(6)] for _ in range(6)]
    return moments, z_b, z_c


def _case_row(case_id: str, result: dict) -> dict:
    if "max_phi_upper_exact" in result:
        q_check = result.get("q_matrix_bernstein_check", {})
        return {
            "case_id": case_id,
            "status": result["status"],
            "x_interval_exact": result.get("x_interval_exact", ["1/5", "4/5"]),
            "phi_upper_exact": result["max_phi_upper_exact"],
            "q_minimum_bernstein_coefficient_exact": q_check.get("minimum_bernstein_coefficient_exact"),
            "reason": "parent interval before subdivision",
        }
    leaves = result.get("excluded_cells", []) + result.get("retained_cells", [])
    return {
        "case_id": case_id,
        "status": result["status"],
        "subdivision_denominator": result["subdivision_denominator"],
        "partition_covers_parent": result.get("partition_covers_parent"),
        "leaves": leaves,
        "reason": "every output leaf is excluded or explicitly retained",
    }


def run(out_dir: Path = DEFAULT_OUT) -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic directory: {out_dir}")
    moments, z_b, z_c = _fixture()
    kwargs = {
        "moment_box": moments,
        "x_interval": ["1/5", "4/5"],
        "q_upper_by_kernel": ["0", "0", "0"],
        "z_b": z_b,
        "z_c": z_c,
        "lambdas": ["0", "0", "0"],
    }
    parent = verify_complex_matrix_rational_dual(**kwargs)
    subdivided = verify_complex_matrix_rational_dual_subdivided(**kwargs, max_cells=8, max_depth=4)
    budget = verify_complex_matrix_rational_dual_subdivided(**kwargs, max_cells=1, max_depth=4)
    depth_cap = verify_complex_matrix_rational_dual_subdivided(**kwargs, max_cells=8, max_depth=0)
    cases = {"parent": parent, "subdivided": subdivided, "budget_stop": budget, "depth_cap": depth_cap}
    rows = [_case_row(name, result) for name, result in cases.items()]
    out_dir.mkdir(parents=True, exist_ok=False)

    fig, (ax, ax_count) = plt.subplots(1, 2, figsize=(12.5, 5.5))
    cells = [
        ("parent: q unproved", Fraction(1, 5), Fraction(4, 5), "#bb5a5a", "q_min=−9/100; Φ=−1"),
        ("left child: excluded", Fraction(1, 5), Fraction(1, 2), "#4b8f57", "q_min=0; Φ=−1"),
        ("right child: excluded", Fraction(1, 2), Fraction(4, 5), "#4b8f57", "q_min=0; Φ=−1"),
        ("budget: left unvisited", Fraction(1, 5), Fraction(1, 2), "#9a9a9a", "q and Φ not evaluated"),
        ("budget: right unvisited", Fraction(1, 2), Fraction(4, 5), "#9a9a9a", "q and Φ not evaluated"),
        ("depth cap: parent retained", Fraction(1, 5), Fraction(4, 5), "#c99035", "q_min=−9/100; Φ=−1"),
    ]
    y_positions = list(range(len(cells)))[::-1]
    for y, (label, lo, hi, color, annotation) in zip(y_positions, cells):
        ax.plot([float(lo), float(hi)], [y, y], color=color, linewidth=8, solid_capstyle="butt")
        ax.text(float((lo + hi) / 2), y + 0.12, annotation,
                ha="center", va="bottom", fontsize=7)
    ax.axvline(0.5, color="#333333", linestyle="--", linewidth=1)
    ax.set_yticks(y_positions, [cell[0] for cell in cells], fontsize=8)
    ax.set_xlim(0.15, 0.85)
    ax.set_xlabel("x interval; all cells together cover [1/5, 4/5]")
    ax.set_title("Exact midpoint subdivision and retained cells")
    ax.grid(axis="x", alpha=0.2)

    counts = [
        ("parent", 1, 0),
        ("subdivided", subdivided["subdivision_denominator"]["evaluated_cells"],
         subdivided["subdivision_denominator"]["excluded_leaves"]),
        ("cap=1", budget["subdivision_denominator"]["evaluated_cells"],
         budget["subdivision_denominator"]["budget_stop"]),
        ("depth=0", depth_cap["subdivision_denominator"]["evaluated_cells"],
         depth_cap["subdivision_denominator"]["retained_leaves"]),
    ]
    x = list(range(len(counts)))
    evaluated = [row[1] for row in counts]
    terminal = [row[2] for row in counts]
    ax_count.bar(x, evaluated, color="#477ca8", label="evaluated nodes")
    ax_count.bar(x, terminal, bottom=evaluated, color="#d2943e", label="excluded or retained leaves")
    ax_count.set_xticks(x, [row[0] for row in counts])
    ax_count.set_ylabel("exact node/leaf counts")
    ax_count.set_title("Evaluation and stopping budgets")
    ax_count.legend(fontsize=8)
    fig.suptitle("Complex q-PSD proof: split only Bernstein-unproved cells", y=1.02)
    fig.tight_layout()
    fig.savefig(out_dir / "subdivision_cells.png", dpi=160, bbox_inches="tight")
    plt.close(fig)

    summary = {
        "schema": "wilson-f-complex-matrix-rational-dual-subdivision-diagnostic-v1",
        "classification": "SYNTHETIC_EXACT_RATIONAL_SUBDIVISION_ONLY",
        "cases": cases,
        "scenario_rows": rows,
        "scenario_denominator": {"planned": 4, "valid": 4, "failed": 0, "abstained": 0},
        "physical_evidence_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "fixture_identity": "q(x)=(x-1/2)^2 E11, phi=-1 on the full parent moment box",
        "text_flow": (
            "[1/5,4/5] Bernstein coefficient is negative -> split at exact midpoint -> both child q polynomials prove PSD "
            "and phi=-1 -> exclude both leaves; cap or depth leaves remain explicitly retained"
        ),
        "limitations": [
            "only exact midpoint subdivision is implemented; no adaptive split selection",
            "the synthetic quadratic q fixture does not establish useful coverage for production moment boxes",
            "unproved cells, zero margins, and budget-unvisited cells are retained",
            "no production matrices, joint coverage, q/thermal/mixed contamination receipts, or force error budget are used",
        ],
        "source_paths": list(SOURCE_PATHS),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    protocol = {
        "schema": "wilson-f-complex-matrix-rational-dual-subdivision-protocol-v1",
        "parent_x_interval": ["1/5", "4/5"],
        "q_matrix": "(x-1/2)^2 E11 with exact rational rank-one Z_B",
        "split_rule": "exact rational midpoint; only when a principal-minor Bernstein sufficient proof fails",
        "cell_exclusion": "q PSD proven on the entire child and exact complex phi upper bound strictly below zero",
        "stop_rule": "unvisited due to max_cells, or unproved at max_depth, stays in retained_cells",
        "partition_rule": "all child intervals are closed, adjacent at their common midpoint, and cover the parent interval",
    }
    (out_dir / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    readme = """# F-lane complex q-PSD subdivision: synthetic CPU diagnostic

**Exact synthetic rational fixture only. No production Wilson data or sealed
inputs were read; `physical_score=null`, and F remains
`GROUND_STATE_FORCE_UNCERTIFIED`.**

The fixed witness has `V† Z_B V = (x-1/2)^2 E11` on `[1/5,4/5]`. The parent
Bernstein sufficient proof has minimum coefficient `-9/100`, so the unsplit
checker retains it even though the polynomial is nonnegative. Exact midpoint
subdivision creates `[1/5,1/2]` and `[1/2,4/5]`; each child has nonnegative
Bernstein coefficients. For the synthetic moment box the exact dual pairing is
`phi=-1` on both cells, so the subdivided checker excludes both. This shows the
subdivision can recover a proof missed by the parent Bernstein hull.

The cap control evaluates only the parent (`max_cells=1`), splits it, then
retains both unvisited children. The depth control (`max_depth=0`) retains the
whole parent. The routine requires a strict negative pairing on every excluded
cell; zero margins and cells with insufficient q-PSD proof remain retained.

![Exact midpoint subdivision cells and stopping counts](subdivision_cells.png)

Text flow: `parent Bernstein minimum < 0 -> exact midpoint split -> child q PSD
proof + strict phi < 0 -> exclude each child; any unvisited or unproved child
remains in the output partition`. Source/artifact hashes and exact cell bounds
are included in the report directory.

This prototype uses deterministic midpoint splitting only. It has not been
connected to the production reader and gives no evidence about the width or
coverage of real Wilson matrix boxes, omitted-spectrum/thermal/mixed bounds,
matched `Nt=16/32` force, or its error budget.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(json.dumps(source_hashes, indent=2, sort_keys=True) + "\n")
    artifact_names = ("README.md", "subdivision_cells.png", "protocol.json", "summary.json", "source_hashes.json")
    artifact_hashes = {name: _sha256(out_dir / name) for name in artifact_names}
    (out_dir / "artifact_hashes.json").write_text(
        json.dumps({"artifacts": artifact_hashes}, indent=2, sort_keys=True) + "\n"
    )
    return summary


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(run(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
