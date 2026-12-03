"""Synthetic stress test for the conditional q/h monotonicity force bound."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np

from .force_budget import (
    propagate_absolute_force_budget_with_joint_monotone_q_log,
    propagate_absolute_force_budget_with_monotone_qh_joint_log,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/wilson_loop/monotone_qh_force_budget_20261204_v1"
SOURCE_FILES = (
    "tasks/wilson_loop/force_budget.py",
    "tasks/wilson_loop/monotone_qh_joint_force_budget_diagnostic.py",
    "tests/test_wilson_monotone_qh_force_bound.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _positive_spectrum_stress(q_caps: list[float], h_caps: list[float],
                              x_caps: list[float], *, replicates: int,
                              seed: int) -> tuple[np.ndarray, dict]:
    """Draw synthetic forward q, backward h and unrestricted nonnegative x."""
    rng = np.random.default_rng(seed)
    biases = np.empty(replicates, dtype=float)
    max_q = [0.0, 0.0]
    max_h = [0.0, 0.0]
    max_x = [0.0, 0.0]
    for draw in range(replicates):
        d_by_r: list[float] = []
        for r in range(2):
            # q(T) is a positive sum of exp(-gap*T), so q(6) <= q(5).
            amplitudes = rng.uniform(0.05, 1.0, size=3)
            gaps = rng.uniform(0.04, 0.70, size=3)
            q5_raw = float(np.sum(amplitudes * np.exp(-5.0 * gaps)))
            q_scale = rng.uniform(0.05, 0.95) * q_caps[2 * r] / q5_raw
            q5 = q5_raw * q_scale
            q6 = float(np.sum(amplitudes * q_scale * np.exp(-6.0 * gaps)))

            # h(T) = sum B exp[-eps*(Nt-T)] grows with T at fixed Nt.
            eps = rng.uniform(0.01, 0.40, size=3)
            h_amps = rng.uniform(0.05, 1.0, size=3)
            h6_raw = float(np.sum(h_amps * np.exp(-10.0 * eps)))
            h_scale = rng.uniform(0.05, 0.95) * h_caps[2 * r + 1] / h6_raw
            h5 = float(np.sum(h_amps * h_scale * np.exp(-11.0 * eps)))
            h6 = h6_raw * h_scale

            # Mixed-sector x has no time monotonicity assumption.
            x5 = float(rng.uniform(0.0, x_caps[2 * r]))
            x6 = float(rng.uniform(0.0, x_caps[2 * r + 1]))
            assert 0.0 <= q6 <= q5 <= q_caps[2 * r]
            assert 0.0 <= h5 <= h6 <= h_caps[2 * r + 1]
            assert 0.0 <= x5 <= x_caps[2 * r]
            assert 0.0 <= x6 <= x_caps[2 * r + 1]
            max_q[r] = max(max_q[r], q5)
            max_h[r] = max(max_h[r], h6)
            max_x[r] = max(max_x[r], x5, x6)
            d_by_r.append(
                math.log1p(q5 + h5 + x5) - math.log1p(q6 + h6 + x6)
            )
        biases[draw] = d_by_r[1] - d_by_r[0]
    return biases, {
        "maximum_q_T5_by_R": max_q,
        "maximum_h_T6_by_R": max_h,
        "maximum_x_by_R": max_x,
    }


def build(output_dir: Path = DEFAULT_OUT, *, replicates: int = 4096,
          seed: int = 20261204) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")
    if isinstance(replicates, bool) or not isinstance(replicates, int) or replicates < 100:
        raise ValueError("replicates must be an integer >= 100")
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")

    corner_order = ["R2_T5", "R2_T6", "R3_T5", "R3_T6"]
    q = [0.55, 0.50, 0.60, 0.52]
    h = [0.65, 0.80, 0.72, 0.90]
    x = [0.30, 0.25, 0.28, 0.24]
    reference = 1.0
    hx = [hv + xv for hv, xv in zip(h, x)]
    old = propagate_absolute_force_budget_with_joint_monotone_q_log(
        q, hx, reference,
    )
    joint = propagate_absolute_force_budget_with_monotone_qh_joint_log(
        q, h, x, reference,
    )

    biases, maxima = _positive_spectrum_stress(
        q, h, x, replicates=replicates, seed=seed,
    )
    interval = joint["joint_force_bias_interval"]
    enclosed = bool(np.all(biases >= interval[0] - 2e-14)
                    and np.all(biases <= interval[1] + 2e-14))
    q_negative = propagate_absolute_force_budget_with_monotone_qh_joint_log(
        [0.0, 0.0, 0.10, 0.15], [0.0] * 4, [0.0] * 4, reference,
    )
    q_negative_bias = math.log1p(0.10) - math.log1p(0.15)
    q_violation_excluded = not (
        q_negative["joint_force_bias_interval"][0] <= q_negative_bias
        <= q_negative["joint_force_bias_interval"][1]
    )

    h_negative = propagate_absolute_force_budget_with_monotone_qh_joint_log(
        [0.0] * 4, [0.0, 0.0, 0.15, 0.10], [0.0] * 4, reference,
    )
    h_negative_bias = math.log1p(0.15) - math.log1p(0.10)
    h_violation_excluded = not (
        h_negative["joint_force_bias_interval"][0] <= h_negative_bias
        <= h_negative["joint_force_bias_interval"][1]
    )

    output_dir.mkdir(parents=True, exist_ok=False)
    plot_path = output_dir / "monotone_qh_joint_bound.png"
    _plot(plot_path, old, joint, biases, q_negative_bias, h_negative_bias)
    source_hashes = {name: _sha256(ROOT / name) for name in SOURCE_FILES}
    summary = {
        "classification": "SYNTHETIC_CONDITIONAL_FORCE_BOUND_DIAGNOSTIC",
        "force_estimand": "absolute_stout_ground_state_discrete_static_force",
        "physical_score": None,
        "corner_order": corner_order,
        "replicates": replicates,
        "seed": seed,
        "synthetic_upper_bounds": {"q": q, "h": h, "x": x},
        "comparison_without_h_monotonicity": {
            "method": "positive_forward_q_plus_nonnegative_hx",
            "force_interval": old["joint_force_bias_interval"],
            "absolute_force_bound": old["joint_force_bound"],
        },
        "joint_qh_monotonicity_bound": {
            "method": "positive_forward_q_plus_backward_h_monotonicity_and_nonnegative_x",
            "per_R_total_log_intervals": joint["per_R_total_log_intervals"],
            "force_interval": interval,
            "absolute_force_bound": joint["joint_force_bound"],
            "factorized_component_sum": joint["factorized_component_sum"],
            "component_force_bounds": joint["component_force_bounds"],
            "component_gates_pass": joint["component_gates_pass"],
            "total_gate_pass": joint["total_gate_pass"],
            "certification_status": joint["certification_status"],
        },
        "interval_reduction_vs_q_plus_hx": {
            "old_width": old["joint_force_bias_interval"][1]
            - old["joint_force_bias_interval"][0],
            "new_width": interval[1] - interval[0],
            "width_ratio_old_over_new": (
                (old["joint_force_bias_interval"][1]
                 - old["joint_force_bias_interval"][0])
                / (interval[1] - interval[0])
            ),
            "new_interval_is_contained": bool(
                old["joint_force_bias_interval"][0] <= interval[0]
                and interval[1] <= old["joint_force_bias_interval"][1]
            ),
        },
        "positive_spectrum_stress": {
            "planned": replicates,
            "valid": replicates if enclosed else 0,
            "failed": 0 if enclosed else replicates,
            "abstained": 0,
            "all_biases_enclosed": enclosed,
            "observed_min": float(biases.min()),
            "observed_max": float(biases.max()),
            **maxima,
        },
        "negative_controls": {
            "nonmonotone_q": {
                "force_bias": q_negative_bias,
                "claimed_interval": q_negative["joint_force_bias_interval"],
                "precondition_violation_excluded": q_violation_excluded,
            },
            "nonmonotone_h": {
                "force_bias": h_negative_bias,
                "claimed_interval": h_negative["joint_force_bias_interval"],
                "precondition_violation_excluded": h_violation_excluded,
            },
        },
        "physical_evidence_denominators": {
            "measurement_rows": {"planned": 0, "valid": 0, "failed": 0, "abstained": 0},
            "F_certification_gate": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
        "source_hashes": source_hashes,
        "text_flow": [
            "same-snapshot simultaneous q/h/x bounds for the four ordered stout corners",
            "q(6)<=q(5) and h(5)<=h(6); x is only nonnegative and has no time ordering",
            "per-R D interval [-log1p(H6+X6), log1p(Q5+X5)]",
            "cross R=3 and R=2 endpoints to obtain the force-contamination interval",
            "retain separate q/h/x screens and apply the joint interval only to the total systematic gate",
            "source, endpoint, coverage, estimator bridge, positive reference-force, and reviewer receipts are still required",
        ],
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = f"""# Wilson F-lane joint q/h monotonicity bound

This is a synthetic CPU diagnostic for one conditional algebraic bound. It
does not read Wilson measurements or establish the positive transfer-spectrum
premises, endpoint convention, same-snapshot simultaneous coverage, a bridge
from finite-T effective-energy corrections to the fitted ground-state force,
or independent review. `physical_score` remains null.

For ordered stout corners `R2/T5, R2/T6, R3/T5, R3/T6`, assume
`q(6)<=q(5)`, `h(5)<=h(6)`, and `x>=0` with no time monotonicity. Then

```text
D_R = log[(1+q5+h5+x5)/(1+q6+h6+x6)]
D_R in [-log1p(H6+X6), log1p(Q5+X5)]
force correction = D_3 - D_2
```

The separate screens remain q `[-log1p(Q2,5), log1p(Q3,5)]`, h
`[-log1p(H3,6), log1p(H2,6)]`, and x
`[-log1p(X3,6)-log1p(X2,5), log1p(X3,5)+log1p(X2,6)]`.
The new joint interval replaces their sum only for the total systematic
screen. The q-only comparison keeps h+x nonnegative without using h's
backward-thermal ordering.

For the fixed synthetic caps, the q-only interval width is
`{summary['interval_reduction_vs_q_plus_hx']['old_width']:.8f}` and the joint
q/h interval width is `{summary['interval_reduction_vs_q_plus_hx']['new_width']:.8f}`
(shrink factor `{summary['interval_reduction_vs_q_plus_hx']['width_ratio_old_over_new']:.4f}`).
The seeded stress draws were enclosed: `{summary['positive_spectrum_stress']['valid']}/{replicates}`.
Both deliberately nonmonotone q and h controls fall outside their claimed
conditional intervals, showing that the ordering assumptions are operative.

![Joint q/h bound, synthetic stress draws, and data-flow gates](monotone_qh_joint_bound.png)

Text flow: `same-snapshot simultaneous Q/H/X -> independently reviewed
q-forward and h-backward ordering -> per-R D interval -> crossed R force
interval -> preserve component gates and use joint total bound -> source,
coverage, estimator-bridge, positive-force and reviewer gates`. The stress
denominator is `{replicates}/{summary['positive_spectrum_stress']['valid']}/0/0`
for planned/valid/failed/abstained. Physical measurement rows accessed are
`0/0/0/0`; the F certification gate remains `1/0/0/1`. This method result is
conditional and diagnostic-only: C/F stay `NOT_READY/UNCERTIFIED`, F stays
`GROUND_STATE_FORCE_UNCERTIFIED`, and sealed inputs remain closed.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_hashes = {
        name: _sha256(output_dir / name)
        for name in ("README.md", "summary.json", "monotone_qh_joint_bound.png")
    }
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps(artifact_hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


def _plot(path: Path, old: dict, joint: dict, biases: np.ndarray,
          q_negative_bias: float, h_negative_bias: float) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch

    fig, axes = plt.subplots(1, 3, figsize=(16, 5.2),
                             gridspec_kw={"width_ratios": [1.05, 1.25, 1.1]})
    old_interval = old["joint_force_bias_interval"]
    new_interval = joint["joint_force_bias_interval"]
    for y, bounds, color in (
        (1, old_interval, "#b97053"),
        (0, new_interval, "#267e8d"),
    ):
        axes[0].plot(bounds, [y, y], linewidth=9, color=color,
                     solid_capstyle="butt")
        axes[0].plot(bounds, [y, y], "|", color="black", markersize=14)
    axes[0].set_yticks([0, 1], ["joint q/h", "q + h+x"])
    axes[0].set_xlabel(r"force contamination $D_3-D_2$")
    axes[0].set_title("Conditional force intervals")
    axes[0].grid(axis="x", alpha=0.25)

    axes[1].hist(biases, bins=45, color="#67a3c4", alpha=0.85,
                 label="positive q/h synthetic draws")
    axes[1].axvline(new_interval[0], color="#14535c", linestyle="--")
    axes[1].axvline(new_interval[1], color="#14535c", linestyle="--",
                    label="joint interval")
    axes[1].axvline(q_negative_bias, color="#b83d37", linewidth=2,
                    label="q ordering violated")
    axes[1].axvline(h_negative_bias, color="#df8b28", linewidth=2,
                    label="h ordering violated")
    axes[1].set_xlabel(r"force contamination $D_3-D_2$")
    axes[1].set_ylabel("synthetic draw count")
    axes[1].set_title("Stress and precondition controls")
    axes[1].legend(fontsize=7)
    axes[1].grid(alpha=0.2)

    axes[2].set_xlim(0, 1)
    axes[2].set_ylim(0, 1)
    axes[2].axis("off")
    axes[2].set_title("Assumption-to-decision flow")
    boxes = [
        (0.07, 0.76, "same-source Q/H/X bounds\n+ endpoint / normalization review"),
        (0.07, 0.49, r"$q(6)\leq q(5),\ h(5)\leq h(6)$" + "\n"
         + r"$D_R\in[-\log(1+H_6+X_6),\log(1+Q_5+X_5)]$"),
        (0.07, 0.22, "cross R endpoints -> force interval\nkeep component screens; joint total bound"),
    ]
    for idx, (x0, y0, label) in enumerate(boxes):
        axes[2].add_patch(FancyBboxPatch(
            (x0, y0), 0.86, 0.15, boxstyle="round,pad=0.015",
            facecolor="#edf4f6", edgecolor="#526777",
        ))
        axes[2].text(0.5, y0 + 0.075, label, ha="center", va="center", fontsize=7.7)
        if idx < 2:
            axes[2].annotate("", xy=(0.5, y0 - 0.08), xytext=(0.5, y0),
                             arrowprops={"arrowstyle": "->", "lw": 1.2})
    axes[2].text(0.5, 0.04, "missing source/coverage/bridge/review -> ABSTAIN",
                 ha="center", color="#9a302b", fontsize=7.5)
    fig.suptitle("Wilson F lane: conditional q/h joint force bound", fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
