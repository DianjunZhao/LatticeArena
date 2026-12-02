"""Show the boxwise denominator-witness rule on a crossed synthetic F0 union."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np

from tasks.optimize_gaussian.d06_reference_f0_robust import (
    reference_union_robust_iut_decision,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/d06_union_denominator_witness_20261203_v1"
SOURCE_PATHS = (
    "tasks/optimize_gaussian/d06_reference_f0_robust.py",
    "tasks/optimize_gaussian/d06_union_denominator_witness_diagnostic.py",
    "tests/test_optimize_d06_reference_f0_union.py",
)
BOXES = [
    {"box_id": "crossed-a", "bounds_by_time": [[2.0, 2.0], [1.0, 1.0],
                                                   [2.0, 2.0], [1.0, 1.0]]},
    {"box_id": "crossed-b", "bounds_by_time": [[1.0, 1.0], [2.0, 2.0],
                                                   [1.0, 1.0], [2.0, 2.0]]},
]
N_BLOCKS = 2000


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _crossed_q() -> np.ndarray:
    q = np.zeros((N_BLOCKS, 3, 4), dtype=np.float64)
    q[: N_BLOCKS // 2, 0, :] = [1.0, 2.0, 1.0, 2.0]
    q[N_BLOCKS // 2 :, 0, :] = [2.0, 1.0, 2.0, 1.0]
    return q


def _run_decision(q: np.ndarray) -> dict:
    return reference_union_robust_iut_decision(
        q,
        f0_scale_boxes_by_id=BOXES,
        block_ids=np.arange(10_000, 10_000 + len(q), dtype=np.int64),
        f0_confidence_set_receipt_sha256="a" * 64,
        reference_score_independence_receipt_sha256="b" * 64,
        numerical_error_receipt_sha256="c" * 64,
        alpha_reference=0.01,
        gamma_ps_lower=1.0,
        tv_bound_after_burn_in=0.0,
        burn_in_blocks=0,
        epsilon_num=0.0,
        alpha_total=0.05,
    )


def _witnesses(decision: dict) -> dict[str, list[int]]:
    return decision["positive_denominator_witness"]["witness_block_ids_by_box"]


def _witness_ranges(witnesses: dict[str, list[int]]) -> dict[str, dict[str, int | None]]:
    return {
        box_id: {
            "count": len(ids),
            "first_block_id": ids[0] if ids else None,
            "last_block_id": ids[-1] if ids else None,
        }
        for box_id, ids in witnesses.items()
    }


def run(out_dir: Path = DEFAULT_OUT) -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite witness report: {out_dir}")
    q = _crossed_q()
    crossed = _run_decision(q)
    missing_q = np.zeros_like(q)
    missing_q[:, 0, :] = [1.0, 2.0, 1.0, 2.0]
    missing = _run_decision(missing_q)
    if crossed["status"] != "CONDITIONAL_F0_ROBUST_IUT_PASS":
        raise RuntimeError(f"crossed-box fixture did not pass: {crossed['status']}")
    if missing["status"] != "CONDITIONAL_F0_ROBUST_IUT_ABSTAIN":
        raise RuntimeError(f"missing-box control did not abstain: {missing['status']}")

    out_dir.mkdir(parents=True, exist_ok=False)
    fig, (risk_ax, matrix_ax, flow_ax) = plt.subplots(
        1, 3, figsize=(15.5, 5.5), gridspec_kw={"width_ratios": [1.25, 0.8, 1.1]},
        constrained_layout=True,
    )
    xs = np.arange(N_BLOCKS)
    colors = {"crossed-a": "#176B78", "crossed-b": "#9A4D8A"}
    for box_id, values in zip(
        crossed["reference_union_box_ids"],
        [row["blockwise_trainable_risk_lower"] for row in crossed["boxwise_decisions"]],
    ):
        risk_ax.plot(xs, values, linewidth=1.2, color=colors[box_id], label=f"{box_id} lower risk")
    risk_ax.axhline(0.0, color="#333333", linestyle="--", linewidth=1.0)
    risk_ax.axvline(N_BLOCKS // 2, color="#555555", linestyle=":", linewidth=1.0)
    risk_ax.axvspan(0, N_BLOCKS // 2, color=colors["crossed-a"], alpha=0.08)
    risk_ax.axvspan(N_BLOCKS // 2, N_BLOCKS, color=colors["crossed-b"], alpha=0.08)
    risk_ax.set_xlabel("planned macroblock index")
    risk_ax.set_ylabel("worst-case Trainable-W block-risk lower bound")
    risk_ax.set_title("Each F0 box has its own positive blocks")
    risk_ax.legend(fontsize=8)
    risk_ax.grid(alpha=0.2)

    matrix_ax.axis("off")
    matrix_ax.set_title("Witness requirement by box")
    rows = ["crossed-a", "crossed-b"]
    columns = ["disjoint witnesses", "missing-box control"]
    values = np.asarray([[1, 1], [1, 0]], dtype=int)
    for i, row in enumerate(rows):
        matrix_ax.text(-0.08, 1.0 - i * 0.42 - 0.18, row, ha="right", va="center", fontsize=9)
        for j in range(2):
            y = 0.75 - i * 0.42
            x = 0.17 + j * 0.50
            yes = bool(values[i, j])
            rect = FancyBboxPatch(
                (x, y), 0.36, 0.25, boxstyle="round,pad=0.015",
                facecolor="#DDF2E5" if yes else "#FBE6E6",
                edgecolor="#26734D" if yes else "#9B2C2C", linewidth=1.0,
            )
            matrix_ax.add_patch(rect)
            matrix_ax.text(x + 0.18, y + 0.125, "witness" if yes else "none",
                           ha="center", va="center", fontsize=8,
                           color="#1E5B3C" if yes else "#8A2929")
    matrix_ax.text(0.35, 0.98, columns[0], ha="center", va="top", fontsize=8)
    matrix_ax.text(0.85, 0.98, columns[1], ha="center", va="top", fontsize=8)
    matrix_ax.text(0.53, 0.08, "PASS if every box has a uniform witness;\nblock IDs may differ.",
                   ha="center", va="center", fontsize=8, color="#333333")
    matrix_ax.set_xlim(-0.38, 1.35)
    matrix_ax.set_ylim(0, 1)

    flow_ax.set_xlim(0, 1)
    flow_ax.set_ylim(0, 1)
    flow_ax.axis("off")
    flow_ax.set_title("Conditional proof flow")
    flow_boxes = [
        (0.50, 0.84, "Independent joint F0 set\ntrue f0 is fixed in some box"),
        (0.50, 0.63, "For every box: find any planned block\nwith uniform lower risk > epsilon_num"),
        (0.50, 0.42, "The containing box's witness\ncontradicts fixed-null zero risk"),
        (0.50, 0.21, "Apply one Markov radius + both\nIUT contrasts; no alpha per box"),
    ]
    for i, (cx, cy, label) in enumerate(flow_boxes):
        box = FancyBboxPatch(
            (cx - 0.42, cy - 0.075), 0.84, 0.15,
            boxstyle="round,pad=0.012,rounding_size=0.02",
            linewidth=1.0, edgecolor="#176B78" if i < 3 else "#9B2C2C",
            facecolor="#EAF4F4" if i < 3 else "#FBECEC",
        )
        flow_ax.add_patch(box)
        flow_ax.text(cx, cy, label, ha="center", va="center", fontsize=8)
        if i < len(flow_boxes) - 1:
            flow_ax.add_patch(FancyArrowPatch(
                (cx, cy - 0.085), (cx, flow_boxes[i + 1][1] + 0.085),
                arrowstyle="-|>", mutation_scale=10, linewidth=1.0, color="#4A5568",
            ))
    flow_ax.text(0.5, 0.04, "Synthetic placeholder receipts; not production evidence",
                 ha="center", va="center", fontsize=7, color="#8A2929")
    fig.savefig(out_dir / "boxwise_denominator_witnesses.png", dpi=170)
    plt.close(fig)

    witness_map = _witnesses(crossed)
    missing_map = _witnesses(missing)
    summary = {
        "schema": "optimize-d06-boxwise-denominator-witness-diagnostic-v1",
        "classification": "SYNTHETIC_IUT_DENOMINATOR_RULE_METHOD_STUDY",
        "certified": False,
        "physical_score": None,
        "n_blocks": N_BLOCKS,
        "f0_boxes": BOXES,
        "decision": {
            "status": crossed["status"],
            "contrast_lower_bounds": {
                arm: row["lower_bound"] for arm, row in crossed["contrast_tests"].items()
            },
            "witness_block_id_ranges_by_box": _witness_ranges(witness_map),
            "common_witness_block_ids": crossed["positive_denominator_witness"][
                "common_witness_block_ids"
            ],
            "positive_for_every_box": crossed["positive_denominator_witness"][
                "observed_for_every_reference_in_union"
            ],
        },
        "missing_box_negative_control": {
            "status": missing["status"],
            "witness_block_id_ranges_by_box": _witness_ranges(missing_map),
            "positive_for_every_box": missing["positive_denominator_witness"][
                "observed_for_every_reference_in_union"
            ],
        },
        "denominators": {
            "scenarios": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
            "crossed_case_boxes": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
            "missing_control_boxes": {"planned": 2, "valid": 1, "failed": 0, "abstained": 1},
            "planned_blocks_per_scenario": {"planned": N_BLOCKS, "valid": N_BLOCKS,
                                             "failed": 0, "abstained": 0},
            "physical_evidence": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
        "assumptions_and_limits": [
            "the finite union is assumed to have independent candidate-blind coverage; placeholder digests do not authenticate it",
            "each per-box block lower is outward exact for the stored synthetic binary64 inputs; the diagnostic uses zero epsilon_num",
            "the example is a denominator-rule fixture, not a Markov coverage simulation or physical run",
            "the scored-path gap/TV, D04 source, numerical receipt and independent review are not real evidence",
        ],
        "text_flow": "covered F0 union -> each box has its own uniform positive macroblock witness -> true f0 belongs to a covered box -> one fixed-null contradiction -> one Markov radius -> both IUT contrasts -> pass; if any box lacks a witness, abstain",
        "source_paths": list(SOURCE_PATHS),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    protocol = {
        "schema": "optimize-d06-boxwise-denominator-witness-protocol-v1",
        "n_blocks": N_BLOCKS,
        "boxes": BOXES,
        "epsilon_num": 0.0,
        "decision_rule": "require at least one planned block with uniform lower W-risk > epsilon_num in every box; witness IDs may differ by box",
        "negative_control": "one box has no positive lower witness and must abstain even when the other box has one",
        "synthetic_receipts": True,
        "physical_score": None,
    }
    (out_dir / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(json.dumps(source_hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    readme = f"""# D06 F0-union denominator witnesses may differ by box

**Synthetic rule diagnostic only.** No source-authorized Optimize run, real D04 F0 bytes, production receipts or sealed inputs are used. `physical_score=null`.

For each F0 box `B_k`, the reducer computes a per-planned-block outward lower bound `w_b(B_k) = inf_(f0 in B_k) X_W,b(f0) − epsilon_num`. Require `w_b(B_k)>0` for at least one block in **each** box. The witness ID may differ across boxes. Conditional on the independent reference event, the true `f0` is fixed and belongs to at least one covered box, say `B_k*`; that box's uniform block lower then gives a positive observed bounded loss at the fixed true `f0`. Under the fixed null `E[X_W(f0)]=0` with `X_W≥0`, every stationary block loss is zero almost surely, so this observation is the required contradiction; the same fixed-null Markov radius and one path-TV event still apply. A common block across all boxes is a stronger sufficient condition, not necessary.

The left panel shows two boxes with disjoint witness block IDs: `crossed-a` is witnessed in the first half and `crossed-b` in the second. Both frozen IUT contrasts have positive lower bounds and the union passes conditionally. The middle panel shows a negative control where one box has no witness; the union abstains. The right panel diagrams the proof conditions. This is a deterministic reducer fixture; placeholder receipt hashes, `gamma_ps_lower=1`, and `TV=0` do not authenticate or calibrate a real chain.

![Boxwise positive-denominator witnesses with disjoint block IDs](boxwise_denominator_witnesses.png)

Normal case: status `{crossed['status']}`, shared-budget SLSQP lower `{crossed['contrast_tests']['same_budget_slsqp']['lower_bound']:.6g}`, fixed degree-4 lower `{crossed['contrast_tests']['degree4_chebyshev']['lower_bound']:.6g}`. Witness counts: `crossed-a={len(witness_map['crossed-a'])}`, `crossed-b={len(witness_map['crossed-b'])}`; common witness count `0`. Negative control: `{missing['status']}` with per-box witness counts `{ {key: len(value) for key, value in missing_map.items()} }`.

Text flow: `independent covered F0 union -> every box has at least one uniform positive block lower -> true f0 lies in a box with a witness -> fixed-null zero-risk contradiction -> one Markov radius and one TV correction -> both IUT contrasts -> pass`; a missing box witness yields `ABSTAIN`.

The derivation is conditional on frozen candidate/score maps and a path-level gap/TV receipt. It does not establish D04 coverage, candidate/reference independence, source semantics, `epsilon_num`, or any physical risk. Planned/valid/failed/abstained: scenarios `2/2/0/0`; crossed-case boxes `2/2/0/0`; negative-control boxes `2/1/0/1`; each synthetic scenario includes 2,000 macroblocks; physical evidence `1/0/0/1`.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_names = (
        "README.md", "boxwise_denominator_witnesses.png", "summary.json",
        "protocol.json", "source_hashes.json",
    )
    artifacts = {name: _sha256(out_dir / name) for name in artifact_names}
    (out_dir / "artifact_hashes.json").write_text(json.dumps({"artifacts": artifacts}, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(run(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
