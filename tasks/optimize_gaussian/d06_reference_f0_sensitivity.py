"""Deterministic shared-reference sensitivity screen for Optimize D06.

The one-dimensional common multiplicative f0 perturbation is illustrative only.
It is not a confidence set, data reader, or production statistical receipt.
"""
from __future__ import annotations

import argparse
import csv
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

from tasks.optimize_gaussian.bounded_block_risk import R_STAR, bounded_block_scores

DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/d06_reference_f0_sensitivity_20261202_v1"
SCALE_MIN = 0.55
SCALE_MAX = 1.45
N_SCALE = 1801
ROBUST_HALF_WIDTHS = (0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40)

# Three paired illustrative macroblocks, four frozen time points, and the
# same three-arm ordering used by bounded_block_risk.bounded_block_scores.
Q_SNAPSHOT = np.array([
    [[1.05, 1.10, 1.15, 1.20], [1.40, 1.45, 1.50, 1.55], [1.32, 1.38, 1.42, 1.48]],
    [[1.08, 1.12, 1.18, 1.22], [1.44, 1.48, 1.53, 1.58], [1.35, 1.40, 1.45, 1.50]],
    [[1.02, 1.09, 1.17, 1.19], [1.38, 1.47, 1.52, 1.56], [1.30, 1.36, 1.44, 1.49]],
], dtype=np.float64)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def evaluate_shared_f0_scale(scale: float) -> dict[str, float]:
    """Return arm risks and IUT contrasts when true f0 is scale * f0_hat."""
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("the f0 scale must be finite and strictly positive")
    scores = bounded_block_scores(Q_SNAPSHOT / float(scale))
    risks = scores.mean(axis=0)
    return {
        "f0_scale": float(scale),
        "risk_trainable_w": float(risks[0]),
        "risk_same_budget_slsqp": float(risks[1]),
        "risk_degree4_chebyshev": float(risks[2]),
        "contrast_slsqp": float(risks[1] - R_STAR * risks[0]),
        "contrast_chebyshev": float(risks[2] - R_STAR * risks[0]),
    }


def profile() -> tuple[list[dict[str, float]], list[dict[str, float]]]:
    scales = np.linspace(SCALE_MIN, SCALE_MAX, N_SCALE)
    rows = [evaluate_shared_f0_scale(float(scale)) for scale in scales]
    robust_rows: list[dict[str, float]] = []
    for half_width in ROBUST_HALF_WIDTHS:
        mask = (scales >= 1.0 - half_width) & (scales <= 1.0 + half_width)
        selected = [row for row, keep in zip(rows, mask, strict=True) if bool(keep)]
        if not selected:
            raise RuntimeError("robust f0 interval contains no profile grid point")
        robust_rows.append({
            "relative_half_width": float(half_width),
            "f0_scale_lower": 1.0 - float(half_width),
            "f0_scale_upper": 1.0 + float(half_width),
            "worst_contrast_slsqp": min(row["contrast_slsqp"] for row in selected),
            "worst_contrast_chebyshev": min(row["contrast_chebyshev"] for row in selected),
            "robust_joint_margin": min(
                min(row["contrast_slsqp"], row["contrast_chebyshev"]) for row in selected
            ),
        })
    return rows, robust_rows


def _write_csv(path: Path, rows: list[dict[str, float]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _plot(path: Path, rows: list[dict[str, float]],
          robust_rows: list[dict[str, float]]) -> None:
    scales = np.array([row["f0_scale"] for row in rows])
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.1), constrained_layout=True)
    for key, label, color in (
        ("risk_trainable_w", "Trainable-W", "#4C78A8"),
        ("risk_same_budget_slsqp", "Same-budget SLSQP", "#F58518"),
        ("risk_degree4_chebyshev", "Degree-4 Chebyshev", "#54A24B"),
    ):
        axes[0].plot(scales, [row[key] for row in rows], label=label, color=color, linewidth=2)
    axes[0].axvspan(0.95, 1.05, color="#72B7B2", alpha=0.18, label="illustrative ±5% f0 set")
    axes[0].axvline(1.0, color="#333333", linestyle=":")
    axes[0].set_xlabel("Shared true/reference f0 scale")
    axes[0].set_ylabel("Mean bounded block-risk")
    axes[0].set_title("A shared f0 shift moves all three arms")
    axes[0].set_ylim(0.0, 1.02)
    axes[0].grid(True, alpha=0.25)
    axes[0].legend(frameon=False, fontsize=8)

    widths = [row["relative_half_width"] for row in robust_rows]
    axes[1].plot(widths, [row["worst_contrast_slsqp"] for row in robust_rows],
                 marker="o", label="Worst SLSQP contrast", color="#F58518")
    axes[1].plot(widths, [row["worst_contrast_chebyshev"] for row in robust_rows],
                 marker="o", label="Worst Chebyshev contrast", color="#54A24B")
    axes[1].plot(widths, [row["robust_joint_margin"] for row in robust_rows],
                 marker="s", linestyle="--", label="Joint robust margin", color="#4C78A8")
    axes[1].axhline(0.0, color="#333333", linewidth=1)
    axes[1].set_xlabel("Relative half-width of common f0 set")
    axes[1].set_ylabel("Minimum contrast over that set")
    axes[1].set_title("Robust IUT pass requires both margins > 0")
    axes[1].grid(True, alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("D06 illustrative sensitivity to shared reference f0 uncertainty")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def _readme(source_hash: str, profile_hash: str, robust_hash: str, figure_hash: str,
            rows: list[dict[str, float]], robust_rows: list[dict[str, float]]) -> str:
    return f"""# D06 shared reference f0 sensitivity screen

![Shared f0 reference sensitivity](d06_reference_f0_sensitivity.png)

This deterministic screen uses the production bounded-score map
ell(q)=min((q-1)^2,1), four frozen times t=(2,3,4,5), the three contract arm
positions, and r_star=10/9. It defines a common multiplicative perturbation
f0_true(t)=s*f0_hat(t) for every time and arm, so q_true=q_snapshot/s. The
synthetic q snapshot contains three paired rows; it is a formula illustration,
not a physical sample or statistical interval.

At s=1, the bounded risks are trainable-W={rows[900]["risk_trainable_w"]:.6f},
SLSQP={rows[900]["risk_same_budget_slsqp"]:.6f}, and
Chebyshev={rows[900]["risk_degree4_chebyshev"]:.6f}. The smallest contrast
R_comparator-r_star*R_W over common f0 sets is:

| Common f0 relative half-width | SLSQP worst contrast | Chebyshev worst contrast | Joint robust margin |
|---:|---:|---:|---:|
{chr(10).join(f"| {row['relative_half_width']:.0%} | {row['worst_contrast_slsqp']:.6f} | {row['worst_contrast_chebyshev']:.6f} | {row['robust_joint_margin']:.6f} |" for row in robust_rows)}

For this chosen synthetic profile, the Chebyshev margin stays positive through
a ±25% common-scale envelope but becomes negative by ±30%; the joint robust
decision would then abstain even though the point reference s=1 passes. This
illustrates why f0 statistical uncertainty cannot be represented by the
deterministic epsilon_num. A real confidence set is a correlated vector set
over t, not necessarily a common scale; production inference must optimize the
two paired contrast lower bounds over the reviewed full set and account for
its miss probability in the alpha ledger.

Diagnostic flow:
  independent candidate-blind E-chain -> joint f0 confidence set F0
  -> shared reference propagated through all arms/times
  -> per-block bounded scores -> two paired contrasts
  -> worst contrast over F0 + alpha_ref / Markov / TV ledger
  -> separate epsilon_num and reduction margin -> pass or ABSTAIN

Rows: profile {len(rows)}/{len(rows)}/0/0; robust envelopes {len(robust_rows)}/{len(robust_rows)}/0/0.
Physical evidence 0/0/0/1; physical_score=null; certified=false.
The test snapshot and grid are declared in source SHA-256 {source_hash}.
Profile CSV SHA-256 {profile_hash}; robust-envelope CSV SHA-256 {robust_hash};
figure SHA-256 {figure_hash}. No production data, sealed data, GPU or QUDA was used.
"""


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite existing output: {output_dir}")
    output_dir.mkdir(parents=True)
    profile_rows, robust_rows = profile()
    profile_path = output_dir / "f0_profile.csv"
    robust_path = output_dir / "robust_contrast_by_f0_width.csv"
    figure_path = output_dir / "d06_reference_f0_sensitivity.png"
    readme_path = output_dir / "README.md"
    _write_csv(profile_path, profile_rows)
    _write_csv(robust_path, robust_rows)
    _plot(figure_path, profile_rows, robust_rows)
    source_hash = sha256(Path(__file__).resolve())
    profile_hash = sha256(profile_path)
    robust_hash = sha256(robust_path)
    figure_hash = sha256(figure_path)
    readme_path.write_text(
        _readme(source_hash, profile_hash, robust_hash, figure_hash, profile_rows, robust_rows),
        encoding="utf-8",
    )
    manifest = {
        "schema": "optimize-d06-f0-shared-reference-sensitivity-v1",
        "evidence_class": "deterministic_synthetic_sensitivity_only",
        "physical_evidence_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
        },
        "profile_denominator": {
            "planned": len(profile_rows), "valid": len(profile_rows),
            "failed": 0, "abstained": 0,
        },
        "robust_envelope_denominator": {
            "planned": len(robust_rows), "valid": len(robust_rows),
            "failed": 0, "abstained": 0,
        },
        "source_sha256": source_hash,
        "artifact_sha256": {
            profile_path.name: profile_hash,
            robust_path.name: robust_hash,
            figure_path.name: figure_hash,
            readme_path.name: sha256(readme_path),
        },
        "physical_score": None,
        "certified": False,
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
