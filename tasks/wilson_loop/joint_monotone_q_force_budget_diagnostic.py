"""Synthetic validation of the joint positive-q / nonnegative-hx log bound."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np

from .force_budget import (
    propagate_absolute_force_budget_with_joint_monotone_q_log,
    propagate_absolute_force_budget_with_monotone_q,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/wilson_loop/joint_monotone_q_force_budget_20261203_v1"
SOURCE_FILES = (
    "tasks/wilson_loop/force_budget.py",
    "tasks/wilson_loop/joint_monotone_q_force_budget_diagnostic.py",
    "tests/test_wilson_force_budget.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(output_dir: Path = DEFAULT_OUT, *, replicates: int = 4096,
          seed: int = 20261203) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")
    if isinstance(replicates, bool) or not isinstance(replicates, int) or replicates < 100:
        raise ValueError("replicates must be an integer >= 100")
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")

    # A broad but finite synthetic envelope makes the cross-term saving visible.
    q_bounds = [0.70, 0.65, 0.85, 0.80]  # R2/T5, R2/T6, R3/T5, R3/T6
    hx_bounds = [0.50, 0.30, 0.45, 0.20]
    reference = 1.0
    old = propagate_absolute_force_budget_with_monotone_q(
        q_bounds, hx_bounds, reference,
    )
    joint = propagate_absolute_force_budget_with_joint_monotone_q_log(
        q_bounds, hx_bounds, reference,
    )

    rng = np.random.default_rng(seed)
    q_max_t5 = [0.0, 0.0]
    q_max_t6 = [0.0, 0.0]
    sample_rows: list[dict[str, float]] = []
    for _ in range(replicates):
        q_by_r = []
        for _r in range(2):
            amplitudes = rng.uniform(0.01, 0.5, size=3)
            gaps = rng.uniform(0.05, 0.8, size=3)
            q5 = float(np.sum(amplitudes * np.exp(-5.0 * gaps)))
            q6 = float(np.sum(amplitudes * np.exp(-6.0 * gaps)))
            assert 0.0 <= q6 <= q5
            q_max_t5[_r] = max(q_max_t5[_r], q5)
            q_max_t6[_r] = max(q_max_t6[_r], q6)
            # s is deliberately unconstrained in T except for its supplied cap.
            s5 = float(rng.uniform(0.0, hx_bounds[0 if _r == 0 else 2]))
            s6 = float(rng.uniform(0.0, hx_bounds[1 if _r == 0 else 3]))
            q_by_r.append((q5, q6, s5, s6))
        d2 = math.log1p(q_by_r[0][0] + q_by_r[0][2]) - math.log1p(
            q_by_r[0][1] + q_by_r[0][3]
        )
        d3 = math.log1p(q_by_r[1][0] + q_by_r[1][2]) - math.log1p(
            q_by_r[1][1] + q_by_r[1][3]
        )
        sample_rows.append({"force_bias": d3 - d2})

    sampled = np.asarray([row["force_bias"] for row in sample_rows])
    joint_interval = joint["joint_force_bias_interval"]
    input_bounds_cover = bool(
        q_max_t5[0] <= q_bounds[0] and q_max_t6[0] <= q_bounds[1]
        and q_max_t5[1] <= q_bounds[2] and q_max_t6[1] <= q_bounds[3]
    )
    enclosed = bool(input_bounds_cover
                    and np.all(sampled >= joint_interval[0] - 1e-14)
                    and np.all(sampled <= joint_interval[1] + 1e-14))

    # Negative control: violate q(6) <= q(5) at R=3; the conditional interval
    # correctly does not claim to cover the resulting force bias.
    bad_q = [0.0, 0.0, 0.10, 0.15]
    bad = propagate_absolute_force_budget_with_joint_monotone_q_log(
        bad_q, [0.0] * 4, reference,
    )
    bad_bias = math.log1p(0.10) - math.log1p(0.15)
    negative_control_excluded = not (
        bad["joint_force_bias_interval"][0] <= bad_bias
        <= bad["joint_force_bias_interval"][1]
    )

    output_dir.mkdir(parents=True, exist_ok=False)
    figure_path = output_dir / "joint_log_bound.png"
    _plot(figure_path, old, joint, sampled, bad_bias)
    source_hashes = {
        name: _sha256(ROOT / name) for name in SOURCE_FILES
    }
    summary = {
        "classification": "SYNTHETIC_CONDITIONAL_FORCE_BOUND_DIAGNOSTIC",
        "force_estimand": "absolute_stout_ground_state_discrete_static_force",
        "physical_score": None,
        "replicates": replicates,
        "seed": seed,
        "synthetic_upper_bounds": {
            "q_corner_order": ["R2_T5", "R2_T6", "R3_T5", "R3_T6"],
            "q": q_bounds,
            "s_equals_h_plus_x": hx_bounds,
        },
        "factorized_bound": {
            "q": old["q_force_bound"],
            "hx": old["joint_hx_force_bound"],
            "total": old["q_force_bound"] + old["joint_hx_force_bound"],
        },
        "joint_log_bound": {
            "per_R_total_log_intervals": joint["per_R_total_log_intervals"],
            "force_interval": joint_interval,
            "force_bound": joint["joint_force_bound"],
        },
        "sampled_positive_spectrum_stress": {
            "planned": replicates,
            "valid": replicates if enclosed else 0,
            "failed": 0 if enclosed else replicates,
            "abstained": 0,
            "all_force_biases_enclosed": enclosed,
            "declared_q_caps_cover_sampled_values": input_bounds_cover,
            "observed_min": float(sampled.min()),
            "observed_max": float(sampled.max()),
            "maximum_q_t5_by_R": q_max_t5,
            "maximum_q_t6_by_R": q_max_t6,
        },
        "nonmonotone_q_negative_control": {
            "q": bad_q,
            "force_bias": bad_bias,
            "interval": bad["joint_force_bias_interval"],
            "precondition_violation_excluded": negative_control_excluded,
        },
        "physical_measurement_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
        },
        "source_hashes": source_hashes,
        "text_flow": [
            "four simultaneous q and h+x upper bounds",
            "conditional positive forward spectrum gives q(6) <= q(5)",
            "each R total log correction lies in [-log1p(S6), log1p(Q5+S5)]",
            "cross R=2/R=3 endpoints to bound the force correction",
            "apply component gates and replace only the factorized total bound",
            "missing coverage/spectral receipts -> NOT_READY/UNCERTIFIED, physical_score=null",
        ],
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = f"""# Wilson joint log contamination bound

Synthetic CPU diagnostic for the conditional F-lane force bound. It does not
read Wilson loop data or establish a spectral, coverage, source-matching or
review receipt. `physical_score` remains null.

For each separation R, put `u=q_R(5)`, `v=q_R(6)`, and `s_T=(h+x)_R(T)`.
Under `0 <= v <= u <= Q5` and `0 <= s_T <= S_T`,

`log((1+u+s5)/(1+v+s6))` lies in
`[-log1p(S6), log1p(Q5+S5)]`.

The total force interval is the R=3 interval minus the R=2 interval. This
removes the positive cross term `Q5*S5` present when separately adding
`log1p(Q5)` and `log1p(S5)`. The separate q and h+x component gates are kept.

For the declared synthetic caps, the factorized sum is
`{summary['factorized_bound']['total']:.8f}` and the joint interval gives
`{summary['joint_log_bound']['force_bound']:.8f}`. The positive-spectrum stress
contains `{replicates}`/`{replicates}` force draws. A deliberately nonmonotone
q negative control is outside the claimed interval.

![Joint log interval, stress draws, and conditional data flow](joint_log_bound.png)

Text flow: `simultaneous q/S caps -> positive-spectrum ordering -> per-R joint
log interval -> crossed R-force interval -> component and total budget checks
-> external receipt gates`. This is conditional algebra and synthetic
software validation only. Wilson C/F remain `NOT_READY/UNCERTIFIED`, F remains
`GROUND_STATE_FORCE_UNCERTIFIED`, and sealed inputs stay closed.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_hashes = {
        name: _sha256(output_dir / name)
        for name in ("README.md", "summary.json", "joint_log_bound.png")
    }
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps(artifact_hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


def _plot(path: Path, old: dict, joint: dict, sampled: np.ndarray,
          bad_bias: float) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.0),
                             gridspec_kw={"width_ratios": [1.0, 1.2, 1.1]})
    old_total = old["q_force_bound"] + old["joint_hx_force_bound"]
    new_interval = joint["joint_force_bias_interval"]
    new_total = joint["joint_force_bound"]
    axes[0].bar([0, 1], [old_total, new_total], color=["#bd5b4e", "#2a7f8e"])
    axes[0].set_xticks([0, 1], ["factorized q + hx", "joint log interval"])
    axes[0].set_ylabel("absolute force-bias bound")
    axes[0].set_title("Cross term removed")
    axes[0].grid(axis="y", alpha=0.25)
    for i, value in enumerate((old_total, new_total)):
        axes[0].text(i, value, f"{value:.3f}", ha="center", va="bottom")

    axes[1].hist(sampled, bins=45, color="#69a7cf", alpha=0.85,
                 label="positive-spectrum synthetic draws")
    axes[1].axvline(new_interval[0], color="#174e59", linestyle="--",
                    label="joint interval endpoints")
    axes[1].axvline(new_interval[1], color="#174e59", linestyle="--")
    axes[1].axvline(bad_bias, color="#b33b35", linewidth=2,
                    label="nonmonotone-q negative control")
    axes[1].set_xlabel(r"force contamination $D_3-D_2$")
    axes[1].set_ylabel("count")
    axes[1].set_title("Conditional bound and failed precondition")
    axes[1].legend(fontsize=7)
    axes[1].grid(alpha=0.2)

    axes[2].set_xlim(0, 1)
    axes[2].set_ylim(0, 1)
    axes[2].axis("off")
    axes[2].set_title("Reader flow and boundary")
    boxes = [
        (0.08, 0.73, "simultaneous $Q_5$, $S_5$, $S_6$"),
        (0.08, 0.48, "$q(6)\\leq q(5)$ gives per-R log interval"),
        (0.08, 0.23, "crossed R endpoints -> force interval\nkeep component gates; receipts still required"),
    ]
    for idx, (x, y, label) in enumerate(boxes):
        axes[2].add_patch(FancyBboxPatch(
            (x, y), 0.84, 0.14, boxstyle="round,pad=0.015",
            facecolor="#edf4f6", edgecolor="#526777",
        ))
        axes[2].text(0.5, y + 0.07, label, ha="center", va="center", fontsize=8)
        if idx < 2:
            axes[2].annotate("", xy=(0.5, y - 0.08), xytext=(0.5, y),
                             arrowprops={"arrowstyle": "->", "lw": 1.2})
    axes[2].text(0.5, 0.06, "no spectral/coverage receipt => ABSTAIN",
                 ha="center", color="#9a302b", fontsize=8)
    fig.suptitle("Wilson F lane: joint q and h+x log envelope", fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    result = build()
    print(json.dumps(result, indent=2, sort_keys=True))
