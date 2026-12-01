"""Synthetic diagnostic for D06 robust contrasts over a time-dependent f0 box."""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from tasks.optimize_gaussian.bounded_block_risk import ARMS
from tasks.optimize_gaussian.d06_reference_f0_robust import (
    ALPHA_REFERENCE_DEFAULT,
    _as_fraction,
    _extreme_loss_sum,
    reference_box_block_lower_envelopes,
)

DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/d06_reference_f0_robust_box_20261202_v1"
HALF_WIDTHS = (0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40)
Q_SYNTHETIC = np.array([
    [[1.05, 1.10, 1.15, 1.20], [1.40, 1.45, 1.50, 1.55], [1.32, 1.38, 1.42, 1.48]],
    [[1.08, 1.12, 1.18, 1.22], [1.44, 1.48, 1.53, 1.58], [1.35, 1.40, 1.45, 1.50]],
    [[1.02, 1.09, 1.17, 1.19], [1.38, 1.47, 1.52, 1.56], [1.30, 1.36, 1.44, 1.49]],
], dtype=np.float64)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _shared_scale_minimum(q: np.ndarray, comparator: int, half_width: float) -> float:
    """Exact minimum when all four times and blocks share one scale."""
    scale_lo = _as_fraction(1.0 - half_width)
    scale_hi = _as_fraction(1.0 + half_width)
    x_lo, x_hi = Fraction(1, 1) / scale_hi, Fraction(1, 1) / scale_lo
    n_terms = q.shape[0] * q.shape[2]
    terms: list[tuple[Fraction, Fraction]] = []
    for block in range(q.shape[0]):
        for time in range(q.shape[2]):
            weight = Fraction(1, n_terms)
            terms.append((_as_fraction(float(q[block, comparator, time])), weight))
            terms.append((_as_fraction(float(q[block, 0, time])), -Fraction(10, 9) * weight))
    result = _extreme_loss_sum(terms, x_lower=x_lo, x_upper=x_hi, sense="min")
    return float(result)


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite existing output: {output_dir}")
    output_dir.mkdir(parents=True)
    rows: list[dict[str, float]] = []
    for half_width in HALF_WIDTHS:
        bounds = np.tile([1.0 - half_width, 1.0 + half_width], (4, 1))
        envelopes = reference_box_block_lower_envelopes(
            Q_SYNTHETIC,
            f0_scale_bounds=bounds,
        )
        contrast = envelopes["empirical_contrast_lower"]
        rows.append({
            "relative_half_width": half_width,
            "scale_lower_each_time": 1.0 - half_width,
            "scale_upper_each_time": 1.0 + half_width,
            "trainable_risk_lower_box": envelopes["empirical_trainable_risk_lower"],
            "slsqp_contrast_lower_4d_box": contrast[ARMS[1]],
            "chebyshev_contrast_lower_4d_box": contrast[ARMS[2]],
            "joint_margin_lower_4d_box": min(contrast.values()),
            "slsqp_contrast_lower_shared_scale": _shared_scale_minimum(
                Q_SYNTHETIC, 1, half_width,
            ),
            "chebyshev_contrast_lower_shared_scale": _shared_scale_minimum(
                Q_SYNTHETIC, 2, half_width,
            ),
        })

    csv_path = output_dir / "f0_time_box_profile.csv"
    fig_path = output_dir / "d06_reference_f0_time_box.png"
    readme_path = output_dir / "README.md"
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    widths = [row["relative_half_width"] for row in rows]
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.0), constrained_layout=True)
    axes[0].plot(widths, [row["slsqp_contrast_lower_4d_box"] for row in rows],
                 marker="o", color="#F58518", label="Same-budget SLSQP")
    axes[0].plot(widths, [row["chebyshev_contrast_lower_4d_box"] for row in rows],
                 marker="o", color="#54A24B", label="Degree-4 Chebyshev")
    axes[0].axhline(0.0, color="#333333", linewidth=1)
    axes[0].set_xlabel("Half-width of each independent f0(t) coordinate")
    axes[0].set_ylabel("Empirical contrast lower envelope")
    axes[0].set_title("Four-dimensional box; exact blockwise minima")
    axes[0].grid(True, alpha=0.25)
    axes[0].legend(frameon=False)

    axes[1].plot(widths, [row["slsqp_contrast_lower_shared_scale"] for row in rows],
                 linestyle="--", color="#F58518", label="SLSQP: common scale")
    axes[1].plot(widths, [row["slsqp_contrast_lower_4d_box"] for row in rows],
                 color="#F58518", label="SLSQP: time-specific box")
    axes[1].plot(widths, [row["chebyshev_contrast_lower_shared_scale"] for row in rows],
                 linestyle="--", color="#54A24B", label="Chebyshev: common scale")
    axes[1].plot(widths, [row["chebyshev_contrast_lower_4d_box"] for row in rows],
                 color="#54A24B", label="Chebyshev: time-specific box")
    axes[1].axhline(0.0, color="#333333", linewidth=1)
    axes[1].set_xlabel("Reference-set half-width")
    axes[1].set_ylabel("Worst empirical contrast")
    axes[1].set_title("Discarding cross-time correlation is conservative")
    axes[1].grid(True, alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("D06 reference uncertainty: common multiplier vs positive f0(t) box")
    fig.savefig(fig_path, dpi=180)
    plt.close(fig)

    source_hash = _sha256(Path(__file__).resolve())
    module_path = Path(__file__).with_name("d06_reference_f0_robust.py")
    module_hash = _sha256(module_path)
    rows_hash = _sha256(csv_path)
    figure_hash = _sha256(fig_path)
    smallest = rows[-1]
    max_positive = max(
        row["relative_half_width"]
        for row in rows if row["joint_margin_lower_4d_box"] > 0.0
    )
    readme = f"""# D06 robust f0(t) box diagnostic

![Time-dependent f0 box sensitivity](d06_reference_f0_time_box.png)

This deterministic formula diagnostic extends the earlier common-scale
profile to a four-coordinate positive box. For each time `t=(2,3,4,5)`,
`f0_true(t)/f0_hat(t)` can vary independently within `[1-delta,1+delta]`.
Within a block-time pair, Trainable-W and a comparator use the same scale.
The exact piecewise-quadratic minimum preserves that shared reference; the
blockwise relaxation then allows each paired block to choose its own least
favorable vector, which can only lower the empirical contrast further.

The fixture has three synthetic paired blocks. At the largest tested box
(`delta=40%`), its joint lower-envelope margin is
`{smallest['joint_margin_lower_4d_box']:.6f}`; its largest tested positive
box margin is `delta={max_positive:.0%}`. These are fixture properties, not
statistical power or physical Optimize results. The common-scale curves are a
subset of the 4-D box and are shown to reveal the conservatism from allowing
time-dependent and block-dependent least-favorable choices.

## Inference contract enabled by this helper

If a candidate-blind independent E-chain supplies a genuinely joint outward
confidence set for the full positive `f0(t)` vector, its axis-aligned hull is
a conservative superset. The helper minimizes each block's Trainable-W risk
and both paired contrasts over that hull, retaining the same `f0(t)` in both
arms at a given time. Because each block's lower envelope is no larger than
the score/contrast at any one common reference vector, a positive denominator
witness and positive Markov lower bounds for both lower-envelope contrasts
are sufficient for a robust pass. Conditional on the E-chain, these are fixed
block functions; the independent score chain can use one IUT Markov alpha for
both fixed contrasts. The ledger is
`alpha_reference + alpha_Markov + TV <= alpha_total`; e.g. `0.010 + 0.038 +
0.002 = 0.050`. The helper's predeclared default is
`alpha_reference={ALPHA_REFERENCE_DEFAULT:.3f}` (20% of the total family budget);
the remaining D06 stationary budget is `0.040 - TV`. There is no extra
division by the two IUT contrasts.

For a real use, `alpha_reference` must cover joint confidence-set miss
probability; model-discrepancy bounds must be inside that set; the E-chain and
score chain must be demonstrably independent; the paired macroblock gap and
path-level TV receipts must apply; and `epsilon_num` must hold uniformly over
all admitted `f0(t)` values. The helper checks receipt-hash format only. A
passing output would remain conditional until those source receipts and
independent review are valid.

## Diagram as text

`independent E-chain -> joint positive F0 -> conservative coordinate hull ->
exact per-block shared-f0 lower envelopes -> paired Markov/IUT + alpha_ref/TV
ledger -> separate uniform epsilon_num -> pass or ABSTAIN`

Profile rows `{len(rows)}/{len(rows)}/0/0` (planned/valid/failed/abstained).
Physical evidence `0/0/0/1`; `physical_score=null`; `certified=false`.
No production or sealed data, GPU, or QUDA was read.

Diagnostic source SHA-256 `{source_hash}`; reducer SHA-256 `{module_hash}`;
profile CSV SHA-256 `{rows_hash}`; figure SHA-256 `{figure_hash}`.
"""
    readme_path.write_text(readme, encoding="utf-8")
    manifest = {
        "schema": "optimize-d06-reference-f0-time-box-diagnostic-v1",
        "evidence_class": "deterministic_synthetic_formula_diagnostic",
        "profile_denominator": {"planned": len(rows), "valid": len(rows), "failed": 0, "abstained": 0},
        "physical_evidence_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "source_sha256": source_hash,
        "reducer_sha256": module_hash,
        "artifact_sha256": {
            csv_path.name: rows_hash,
            fig_path.name: figure_hash,
            readme_path.name: _sha256(readme_path),
        },
        "certified": False,
        "physical_score": None,
    }
    (output_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(build(args.output_dir), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
