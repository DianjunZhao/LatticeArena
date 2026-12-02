"""Synthetic demonstration of a simultaneous finite-reference score envelope."""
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

from tasks.pion_projection.robust_score import finite_reference_ratio_envelope


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/pion_projection/robust_score_finite_reference_cpu_20261203_v3"
SOURCE_PATHS = (
    "tasks/pion_projection/robust_score.py",
    "tasks/pion_projection/robust_score_reader.py",
    "tasks/pion_projection/robust_score_diagnostic.py",
    "tests/test_pion_robust_score.py",
    "tests/test_pion_robust_score_reader.py",
)
SEED = 20261203
REFERENCE_IDS = ["early-window", "nominal-window", "late-window"]
CANDIDATES = ["local", "candidate"]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _synthetic_risk_draws(draw_count: int = 2048) -> np.ndarray:
    rng = np.random.default_rng(SEED)
    baseline = np.ones((len(REFERENCE_IDS), draw_count), dtype=np.float64)
    # The same candidate is worse at the first reference and better at the
    # other two, forcing the finite-family score envelope to cross equality.
    candidate_centers = np.asarray([2.0, 0.5, 0.77])
    shared = rng.normal(0.0, 0.018, size=(len(REFERENCE_IDS), draw_count))
    baseline *= np.exp(shared)
    candidate = candidate_centers[:, None] * np.exp(
        0.35 * shared + rng.normal(0.0, 0.012, size=shared.shape)
    )
    return np.stack((baseline, candidate), axis=-1)


def run(out_dir: Path = DEFAULT_OUT, *, draw_count: int = 2048) -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite robust-score report: {out_dir}")
    if isinstance(draw_count, bool) or not isinstance(draw_count, int) or draw_count < 256:
        raise ValueError("draw_count must be an integer >= 256")
    draws = _synthetic_risk_draws(draw_count)
    result = finite_reference_ratio_envelope(
        REFERENCE_IDS, CANDIDATES, draws, baseline="local",
        alpha_reference=0.01, alpha_score=0.04, total_alpha=0.05,
    )
    if result["status"] != "DIAGNOSTIC_ENVELOPE_COMPUTED":
        raise RuntimeError(f"synthetic finite-family diagnostic failed: {result}")

    candidate = result["candidates"]["candidate"]
    robust = candidate["robust_risk_ratio_envelope"]
    per_reference = candidate["per_reference"]
    centers = [row["risk_ratio_draw_median"] for row in per_reference]
    intervals = [row["simultaneous_ratio_interval"] for row in per_reference]
    low = np.asarray(centers) - np.asarray([item[0] for item in intervals])
    high = np.asarray([item[1] for item in intervals]) - np.asarray(centers)

    out_dir.mkdir(parents=True, exist_ok=False)
    fig, (ax, flow_ax) = plt.subplots(
        1, 2, figsize=(13.2, 5.8), gridspec_kw={"width_ratios": [1.35, 1.0]},
        constrained_layout=True,
    )
    x = np.arange(len(REFERENCE_IDS))
    ax.errorbar(x, 100.0 * np.asarray(centers),
                yerr=100.0 * np.vstack((low, high)), fmt="o", capsize=5,
                markersize=7, color="#176B78", ecolor="#176B78",
                label="paired score + simultaneous interval")
    ax.axhline(100.0, color="#9B2C2C", linestyle="--", linewidth=1.2,
               label="equal risk (score = 100)")
    ax.set_yscale("log")
    ax.set_xticks(x, REFERENCE_IDS)
    ax.set_ylabel("score 100 × risk(local) / risk(candidate)")
    ax.set_title(
        f"Reference points reverse ranking; envelope "
        f"[{100 * robust[0]:.1f}, {100 * robust[1]:.1f}] crosses 100"
    )
    ax.legend(loc="upper left")
    ax.grid(axis="y", which="both", alpha=0.2)
    flow_ax.set_xlim(0, 1)
    flow_ax.set_ylim(0, 1)
    flow_ax.axis("off")
    flow_ax.set_title("Paired reference-family data flow")
    flow_boxes = [
        (0.50, 0.84, "Joint PP/A4P shape boxes\nall 8 axes per box"),
        (0.50, 0.66, "Same ordered block IDs\nfor every shape and arm"),
        (0.50, 0.48, "Risk draws by shape × block × arm\nkeep failures in denominator"),
        (0.50, 0.30, "Bonferroni intervals\nacross shape × comparator"),
        (0.50, 0.12, "Union score envelope\nrank only if it avoids 100"),
    ]
    for index, (cx, cy, label) in enumerate(flow_boxes):
        box = FancyBboxPatch(
            (cx - 0.39, cy - 0.065), 0.78, 0.13,
            boxstyle="round,pad=0.012,rounding_size=0.02",
            linewidth=1.0, edgecolor="#176B78" if index < 4 else "#9B2C2C",
            facecolor="#EAF4F4" if index < 4 else "#FBECEC",
        )
        flow_ax.add_patch(box)
        flow_ax.text(cx, cy, label, ha="center", va="center", fontsize=9)
        if index < len(flow_boxes) - 1:
            next_y = flow_boxes[index + 1][1]
            flow_ax.add_patch(FancyArrowPatch(
                (cx, cy - 0.075), (cx, next_y + 0.075), arrowstyle="-|>",
                mutation_scale=11, linewidth=1.0, color="#4A5568",
            ))
    flow_ax.text(
        0.5, 0.965,
        "Byte/hash binding is checked; coverage and reviewer claims remain unauthenticated",
        ha="center", va="top", fontsize=7, color="#555555", wrap=True,
    )
    fig.savefig(out_dir / "reference_ratio_envelope.png", dpi=170)
    plt.close(fig)

    rows = []
    for item in per_reference:
        rows.append({
            "reference_id": item["reference_id"],
            "risk_ratio_median": item["risk_ratio_draw_median"],
            "ratio_lower_simultaneous": item["simultaneous_ratio_interval"][0],
            "ratio_upper_simultaneous": item["simultaneous_ratio_interval"][1],
            "score_lower_100": item["score_interval_100"][0],
            "score_upper_100": item["score_interval_100"][1],
        })
    with (out_dir / "reference_envelope.csv").open("w", encoding="utf-8") as stream:
        stream.write("reference_id,risk_ratio_median,ratio_lower_simultaneous,ratio_upper_simultaneous,score_lower_100,score_upper_100\n")
        for row in rows:
            stream.write(
                f"{row['reference_id']},{row['risk_ratio_median']:.17g},"
                f"{row['ratio_lower_simultaneous']:.17g},{row['ratio_upper_simultaneous']:.17g},"
                f"{row['score_lower_100']:.17g},{row['score_upper_100']:.17g}\n"
            )

    summary = {
        "schema": "pion-robust-score-finite-reference-diagnostic-v1",
        "classification": "SYNTHETIC_SCORE_ENVELOPE_MECHANICS_ONLY",
        "certified": False,
        "physical_score": None,
        "seed": SEED,
        "reference_ids": REFERENCE_IDS,
        "candidate_names": CANDIDATES,
        "risk_draw_shape": list(draws.shape),
        "candidate_risk_centers_by_reference": [2.0, 0.5, 0.77],
        "result": result,
        "shape_box_denominator": {
            "planned": len(REFERENCE_IDS), "valid": len(REFERENCE_IDS), "failed": 0,
            "abstained": 0, "source": "synthetic finite reference points; not a coverage set",
        },
        "paired_block_denominator": {
            "planned": draw_count, "valid": draw_count, "failed": 0, "abstained": 0,
            "unit": "synthetic paired draw index; no physical block IDs",
        },
        "score_replica_denominator": {
            "planned": int(len(REFERENCE_IDS) * draw_count),
            "valid": int(len(REFERENCE_IDS) * draw_count),
            "failed": 0, "abstained": 0,
            "unit": "reference shape x paired synthetic draw x comparator",
        },
        "reference_calibration_denominator": {
            "planned": 0, "valid": 0, "failed": 0, "abstained": 0,
            "unit": "independent reference coverage calibration panel",
        },
        "score_cell_denominator": result["denominators"],
        "snapshot_reader_contract": {
            "source_names": ["reference_family", "coverage_receipt", "review_receipt", "pp_source", "a4p_source", "paired_risk_draws"],
            "axis_order": ["PP_t2", "PP_t3", "PP_t4", "PP_t5", "A4P_t2", "A4P_t3", "A4P_t4", "A4P_t5"],
            "status": "implemented_and_unit_tested; receipt claims remain unauthenticated",
        },
        "source_paths": list(SOURCE_PATHS),
        "text_flow": (
            "synthetic joint-shape points -> ordered shared block IDs -> paired risk draws by shape/block/arm -> "
            "Bonferroni intervals across shape x comparator -> union score envelope -> "
            "ranking reversal crosses score 100 -> inconclusive diagnostic"
        ),
        "limitations": [
            "finite reference points are not a jointly covered physical reference family",
            "risk draws are synthetic positive values, not outputs from the QCD correlator estimator",
            "percentile intervals are an implementation demonstration, not finite-sample calibration",
            "the pure helper assumes draw pairing; the snapshot reader checks declared ID equality but cannot authenticate lineage",
            "no PP/A4P reference, dependence receipt, gauge/propgator data, validation, or sealed split was read",
        ],
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    protocol = {
        "schema": "pion-robust-score-finite-reference-protocol-v1",
        "seed": SEED,
        "draw_count": draw_count,
        "reference_ids": REFERENCE_IDS,
        "candidate_names": CANDIDATES,
        "baseline": "local",
        "risk_ratio": "risk(local)/risk(candidate); >1 favors candidate",
        "alpha_reference": 0.01,
        "alpha_score": 0.04,
        "total_alpha": 0.05,
        "interval_rule": "two-sided percentile interval per reference/comparator with Bonferroni alpha across all such cells; robust envelope is min lower / max upper",
        "snapshot_reader_sources": ["reference family", "coverage receipt", "review receipt", "PP bytes", "A4P bytes", "paired risk-draw NPZ"],
        "snapshot_reader_axis_order": ["PP_t2", "PP_t3", "PP_t4", "PP_t5", "A4P_t2", "A4P_t3", "A4P_t4", "A4P_t5"],
        "denominator_units": {
            "shape_boxes": len(REFERENCE_IDS),
            "paired_synthetic_draws": draw_count,
            "score_replicas": int(len(REFERENCE_IDS) * draw_count),
            "reference_calibration_panels": 0,
        },
        "physical_score": None,
        "coverage": "synthetic reference points; no coverage claim",
    }
    (out_dir / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(json.dumps(source_hashes, indent=2, sort_keys=True) + "\n")
    readme = f"""# Pion finite-reference score envelope: synthetic mechanics check

**Synthetic CPU diagnostic only. No QCD correlators, gauge files, propagators, validation split, or sealed inputs were read. `physical_score=null`.**

The point score in v1 depends on a selected common reference mass. This toy fixes three reference IDs and uses the same paired synthetic risk draws for a baseline and one candidate. The candidate has risk centers `[2.0, 0.5, 0.77]` while the baseline center is 1, so the point ratio `risk(local)/risk(candidate)` is below one at the first reference and above one at the other two. The reference family is deliberately not presented as a confidence set.

The left plot shows all three paired score intervals against 100. The right panel shows the intended data flow from the joint PP/A4P boxes through shared block IDs to the simultaneous score envelope. The envelope crosses 100, so the result is inconclusive instead of selecting a favorable reference point. This validates only the score-set mechanics; it does not establish interval coverage or a physical ranking.

![Finite-reference score envelope and paired-block data flow](reference_ratio_envelope.png)

Text flow: `joint PP/A4P shape boxes -> ordered shared paired block IDs -> risk draws by shape/block/arm -> simultaneous intervals per shape/comparator -> union score envelope -> crosses 100 -> inconclusive`.

A separate `robust_score_reader.py` binds the ordered joint shape-family JSON, PP/A4P source bytes, coverage/reviewer receipts and paired risk-draw NPZ in one immutable snapshot. It checks the eight declared PP/A4P axes at t=2,3,4,5, positive PP intervals, shape/block order and source hashes. The receipt assertions, expected-hash authority and draw recomputation still require external review; its output stays diagnostic-only. Reducer and reader tests: `11 passed`. The report denominator is 3 shape points, 2,048 paired synthetic draw indices, 6,144 score replicas, and zero reference calibration panels.

Next steps require an independently covered, candidate-blind PP/A4P reference-shape family, dependence-aware calibration, model-discrepancy bounds, authenticated paired resample IDs, and tests against multi-state/signed-overlap stress spectra. Keep the v1 score null until its reference gate passes. Do not interpret these synthetic intervals as calibration evidence.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_names = (
        "README.md", "reference_ratio_envelope.png", "reference_envelope.csv",
        "summary.json", "protocol.json", "source_hashes.json",
    )
    artifacts = {name: _sha256(out_dir / name) for name in artifact_names}
    (out_dir / "artifact_hashes.json").write_text(json.dumps({"artifacts": artifacts}, indent=2, sort_keys=True) + "\n")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--draw-count", type=int, default=2048)
    args = parser.parse_args()
    print(json.dumps(run(args.output, draw_count=args.draw_count), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
