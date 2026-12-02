"""Compare a conditional monotone-q force bound with the four-corner bound."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from .force_budget import (
    COMPONENT_FRACTIONS,
    propagate_absolute_force_budget_with_combined_hx,
    propagate_absolute_force_budget_with_monotone_q,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/wilson_loop/monotone_q_force_budget_20261203_v1"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _plot(path: Path, rows: list[dict], example: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.0))
    force = [row["force_scale_lower"] for row in rows]
    for key, color, label in (
        ("legacy_q_cap", "#bd4b3e", "four-corner q cap"),
        ("monotone_q_cap", "#2678b2", "positive-spectrum q cap"),
    ):
        axes[0].plot(force, [row[key] / row["force_scale_lower"] for row in rows],
                     color=color, linewidth=2.2, label=label)
    axes[0].set_xscale("log")
    axes[0].set_yscale("log")
    axes[0].set_xlabel(r"positive force lower bound $f_L$")
    axes[0].set_ylabel("uniform raw q cap / $f_L$")
    axes[0].set_title("Use T=5 monotonicity for q")
    axes[0].grid(True, which="both", alpha=0.25)
    axes[0].legend(fontsize=8)

    labels = ["q", "joint h+x"]
    old = [example["conservative"]["component_force_bounds"]["q"],
           example["conservative"]["joint_hx_force_bound"]]
    new = [example["monotone"]["q_force_bound"],
           example["monotone"]["joint_hx_force_bound"]]
    positions = np.arange(2)
    width = 0.34
    axes[1].bar(positions - width / 2, old, width, label="four-corner triangle",
                color="#e58a7a")
    axes[1].bar(positions + width / 2, new, width, label="signed-interval bound",
                color="#69a7cf")
    axes[1].set_xticks(positions, labels)
    axes[1].set_ylabel("absolute force-error envelope")
    axes[1].set_title("Same synthetic upper bounds")
    axes[1].grid(True, axis="y", alpha=0.25)
    axes[1].legend(fontsize=8)

    axes[2].set_xlim(0, 1)
    axes[2].set_ylim(0, 1)
    axes[2].axis("off")
    boxes = [
        (0.08, 0.72, 0.84, 0.19, "positive forward q, gap > 0\nq(6) ≤ q(5)"),
        (0.08, 0.42, 0.84, 0.19, "q force bias ∈ [−log1p(q₂₅),\n+log1p(q₃₅)]"),
        (0.08, 0.12, 0.84, 0.19, "h+x: arbitrary nonnegative T dependence\nuse crossed endpoint sums"),
    ]
    for x, y, w, h, label in boxes:
        axes[2].add_patch(FancyBboxPatch((x, y), w, h,
            boxstyle="round,pad=0.015", facecolor="#f0f4f7", edgecolor="#526777"))
        axes[2].text(x + w / 2, y + h / 2, label, ha="center", va="center", fontsize=9)
    axes[2].annotate("", xy=(0.5, 0.62), xytext=(0.5, 0.71),
                     arrowprops={"arrowstyle": "->", "lw": 1.5})
    axes[2].annotate("", xy=(0.5, 0.32), xytext=(0.5, 0.41),
                     arrowprops={"arrowstyle": "->", "lw": 1.5})
    axes[2].set_title("Conditional derivation; receipts still required")

    fig.suptitle("Wilson F lane: monotone forward-q error envelope", fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


def _simulate_positive_spectra(seed: int, count: int, q_bounds: list[float],
                               hx_bounds: list[float], analytic: dict) -> dict:
    rng = np.random.default_rng(seed)
    max_total = 0.0
    max_q = 0.0
    max_hx = 0.0
    max_bound_slack = -math.inf
    force_biases = []
    q_biases = []
    hx_biases = []
    for _ in range(count):
        q_values = []
        hx_values = []
        for r_index in range(2):
            amplitudes = rng.uniform(0.005, 0.07, size=2)
            gaps = rng.uniform(0.15, 1.0, size=2)
            q5 = float(np.sum(amplitudes * np.exp(-5.0 * gaps)))
            q6 = float(np.sum(amplitudes * np.exp(-6.0 * gaps)))
            q_values.append((q5, q6))
            offset = 2 * r_index
            hx_values.append((
                float(rng.uniform(0.0, hx_bounds[offset])),
                float(rng.uniform(0.0, hx_bounds[offset + 1])),
            ))
        # Bounds are deliberately chosen to include the generator's full q range.
        q_cap = 2 * 0.07 * math.exp(-5.0 * 0.15)
        if any(q_values[r][t] > q_cap for r in range(2) for t in range(2)):
            raise AssertionError("positive-spectrum q fixture exceeded its analytic cap")
        qflat = [q_values[0][0], q_values[0][1], q_values[1][0], q_values[1][1]]
        hxflat = [hx_values[0][0], hx_values[0][1], hx_values[1][0], hx_values[1][1]]

        delta = [[math.log1p(q_values[r][t] + hx_values[r][t])
                  for t in range(2)] for r in range(2)]
        actual_total = (delta[1][0] - delta[1][1]) - (delta[0][0] - delta[0][1])
        q_bias = ((math.log1p(q_values[1][0]) - math.log1p(q_values[1][1]))
                  - (math.log1p(q_values[0][0]) - math.log1p(q_values[0][1])))
        eta = [[math.log1p(hx_values[r][t] / (1.0 + q_values[r][t]))
                for t in range(2)] for r in range(2)]
        hx_bias = (eta[1][0] - eta[1][1]) - (eta[0][0] - eta[0][1])
        if not math.isclose(actual_total, q_bias + hx_bias, rel_tol=2e-13, abs_tol=2e-15):
            raise AssertionError("q + residual decomposition did not close")

        if abs(q_bias) > analytic["q_force_bound"] + 2e-14:
            raise AssertionError("q monotone interval failed to enclose a positive-spectrum draw")
        if abs(hx_bias) > analytic["joint_hx_force_bound"] + 2e-14:
            raise AssertionError("crossed h+x interval failed to enclose a draw")
        if abs(actual_total) > (analytic["q_force_bound"]
                                + analytic["joint_hx_force_bound"] + 2e-14):
            raise AssertionError("combined bound failed to enclose a positive-spectrum draw")
        max_total = max(max_total, abs(actual_total))
        max_q = max(max_q, abs(q_bias))
        max_hx = max(max_hx, abs(hx_bias))
        max_bound_slack = max(
            max_bound_slack,
            analytic["q_force_bound"] + analytic["joint_hx_force_bound"] - abs(actual_total),
        )
        force_biases.append(actual_total)
        q_biases.append(q_bias)
        hx_biases.append(hx_bias)
    return {
        "seed": seed,
        "planned": count,
        "valid": count,
        "failed": 0,
        "abstained": 0,
        "maximum_absolute_total_bias": max_total,
        "maximum_absolute_q_bias": max_q,
        "maximum_absolute_hx_bias": max_hx,
        "minimum_unused_bound_slack": max_bound_slack,
        "force_bias_quantiles": {
            str(q): float(np.quantile(force_biases, q)) for q in (0.025, 0.5, 0.975)
        },
        "q_bias_quantiles": {
            str(q): float(np.quantile(q_biases, q)) for q in (0.025, 0.5, 0.975)
        },
        "hx_bias_quantiles": {
            str(q): float(np.quantile(hx_biases, q)) for q in (0.025, 0.5, 0.975)
        },
        "meaning": "deterministic generator stress, not a coverage or physics test",
    }


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite {output_dir}")
    output_dir.mkdir(parents=True)

    # A positive two-state forward q family with strict positive gaps. Each
    # corner upper bound covers the full generator range by construction.
    q_cap5 = 2 * 0.07 * math.exp(-5.0 * 0.15)
    q_cap6 = 2 * 0.07 * math.exp(-6.0 * 0.15)
    q_bounds = [q_cap5, q_cap6, q_cap5, q_cap6]
    hx_bounds = [0.04, 0.025, 0.03, 0.05]
    reference = 1.0
    conservative = propagate_absolute_force_budget_with_combined_hx(
        q_bounds, hx_bounds, reference,
    )
    monotone = propagate_absolute_force_budget_with_monotone_q(
        q_bounds, hx_bounds, reference,
    )
    if not (monotone["q_force_bound"] + monotone["joint_hx_force_bound"]
            <= conservative["factorized_q_hx_bound"] + 1e-14):
        raise AssertionError("monotone route should not exceed the factorized four-corner envelope")

    simulation = _simulate_positive_spectra(
        seed=2026120305, count=4096, q_bounds=q_bounds, hx_bounds=hx_bounds,
        analytic=monotone,
    )
    zero_case = propagate_absolute_force_budget_with_monotone_q(
        [0.0] * 4, [0.0] * 4, reference,
    )
    nonmonotone_q_bias = math.log1p(0.02) - math.log1p(0.05)
    nonmonotone_q_claimed_interval = [0.0, math.log1p(0.02)]
    if nonmonotone_q_bias >= nonmonotone_q_claimed_interval[0]:
        raise AssertionError("nonmonotone-q negative control must violate the monotone sign premise")
    scenarios = [
        {"scenario": "positive_two_state_q_and_arbitrary_hx", "status": "VALID_CONDITIONAL",
         "q_force_bound": monotone["q_force_bound"],
         "hx_force_bound": monotone["joint_hx_force_bound"]},
        {"scenario": "zero_q_and_zero_hx_boundary", "status": "VALID_CONDITIONAL",
         "q_force_bound": zero_case["q_force_bound"],
         "hx_force_bound": zero_case["joint_hx_force_bound"]},
        {"scenario": "nonmonotone_signed_q_negative_control", "status": "ABSTAIN_PRECONDITION",
         "q_force_bound": None, "hx_force_bound": None},
    ]
    with (output_dir / "scenario_table.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(scenarios[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(scenarios)

    force_lowers = [10 ** (-2 + 2 * index / 49) for index in range(50)]
    cap_rows = []
    for force_lower in force_lowers:
        cap_rows.append({
            "force_scale_lower": force_lower,
            "legacy_q_cap": math.expm1(COMPONENT_FRACTIONS["q"] * force_lower / 4.0),
            "monotone_q_cap": math.expm1(COMPONENT_FRACTIONS["q"] * force_lower),
            "legacy_hx_cap": math.expm1(COMPONENT_FRACTIONS["x"] * force_lower / 4.0),
            "monotone_hx_cap": math.expm1(COMPONENT_FRACTIONS["x"] * force_lower / 2.0),
        })
    with (output_dir / "cap_sensitivity.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(cap_rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(cap_rows)

    protocol = {
        "schema": "wilson-f-monotone-q-force-envelope-diagnostic-v1",
        "purpose": "derive and stress-test a conditional tighter bound for the absolute stout ground-state discrete force",
        "physical_score": None,
        "lane_status": "GROUND_STATE_FORCE_UNCERTIFIED",
        "inputs": {
            "primary_estimand": "absolute stout ground-state discrete static force U0(3)-U0(2)",
            "primary_effective_energy_T": 5,
            "corner_order": ["R2_T5", "R2_T6", "R3_T5", "R3_T6"],
            "q_bounds": q_bounds,
            "h_plus_x_bounds": hx_bounds,
            "illustrative_positive_force_scale_lower": reference,
            "q_generator": "two positive coefficients in [0.005,0.07], two gaps in [0.15,1.0]",
            "hx_generator": "independent nonnegative values within the four declared corner caps",
        },
        "derivation": {
            "positive_forward_q": "q_R(T)=sum_n a_n exp(-gap_n*T), a_n>=0, gap_n>0",
            "effective_energy_bias": "Ueff(R,5)-E0(R)=delta_R(5)-delta_R(6), delta=log1p(q+h+x)",
            "q_interval": "[-log1p(q_R2(5)), +log1p(q_R3(5))]",
            "joint_hx_interval": "[-log1p(S_R3(6))-log1p(S_R2(5)), +log1p(S_R3(5))+log1p(S_R2(6))], S=h+x",
            "joint_hx_residual": "log1p(S/(1+q)) in [0,log1p(S)] at each corner",
            "method_scope": "conditional algebra for the T=5 effective-energy contamination; transfer to fitted U0 needs its separate model-truncation receipt",
        },
        "precondition_negative_control": {
            "q_T5": 0.02,
            "q_T6": 0.05,
            "delta_q": nonmonotone_q_bias,
            "required_monotone_interval_for_R2": nonmonotone_q_claimed_interval,
            "result": "excluded: q(T+1)>q(T), inconsistent with positive forward spectrum and strictly positive gaps",
        },
        "comparisons": {
            "existing_four_corner_factorized_bound": conservative,
            "monotone_q_bound": monotone,
            "sampled_positive_spectrum_stress": simulation,
        },
        "sampled_positive_spectrum_stress": simulation,
        "scenario_denominator": {
            "planned": 3, "valid": 2, "failed": 0, "abstained": 1,
            "meaning": "two conditional exact-formula cases; signed/nonmonotone-q negative control is ineligible",
        },
        "physical_evidence_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
            "reason": "no matched Nt=16/32 source, simultaneous q/hx coverage, independent spectral review, positive-force lower bound, or fitted-U0 discrepancy receipt",
        },
        "input_hashes": {
            "force_budget.py": sha256(Path(__file__).with_name("force_budget.py")),
            "monotone_q_force_budget_diagnostic.py": sha256(Path(__file__)),
            "test_wilson_force_budget.py": sha256(ROOT / "tests/test_wilson_force_budget.py"),
            "lane_contract_v2.json": sha256(ROOT / "tasks/wilson_loop/lane_contract_v2.json"),
            "lane_contract.py": sha256(ROOT / "tasks/wilson_loop/lane_contract.py"),
        },
    }
    (output_dir / "protocol.json").write_text(
        json.dumps(protocol, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    summary = {
        "schema": protocol["schema"],
        "physical_score": None,
        "lane_status": protocol["lane_status"],
        "scenario_denominator": protocol["scenario_denominator"],
        "physical_evidence_denominator": protocol["physical_evidence_denominator"],
        "conservative_factorized_bound": conservative["factorized_q_hx_bound"],
        "monotone_q_plus_hx_bound": (
            monotone["q_force_bound"] + monotone["joint_hx_force_bound"]
        ),
        "bound_ratio_new_over_conservative": (
            monotone["q_force_bound"] + monotone["joint_hx_force_bound"]
        ) / conservative["factorized_q_hx_bound"],
        "stress_test": simulation,
        "note": "conditional estimator-level algebra only; not a physical or coverage result",
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    _plot(output_dir / "monotone_q_force_envelope.png", cap_rows,
          {"conservative": conservative, "monotone": monotone})
    readme = f"""# Wilson F-lane monotone-q force envelope

**Conditional CPU method diagnostic.** It reads no Wilson measurements, sealed inputs, GPU data or QUDA output. `physical_score=null`; F remains `GROUND_STATE_FORCE_UNCERTIFIED`.

## Derivation

For a positive forward spectrum, the contract defines

```text
q_R(T) = sum_n |Z_n(R)/Z_0(R)|^2 exp(-gap_n(R) T),  gap_n > 0.
```

Therefore `q_R(6) <= q_R(5)`. With `S=h+x >= 0`, write
`delta_R(T)=log(1+q_R(T)+S_R(T)) = log(1+q_R(T)) + eta_R(T)`, where
`eta=log(1+S/(1+q))` lies between zero and `log(1+S)`. The q part of the
T=5 effective-energy contamination is in `[0, log1p(q_R(5))]`; the R=3 minus
R=2 force contribution is in
`[-log1p(q_R2(5)), +log1p(q_R3(5))]`. It needs only the two T=5 q upper bounds.
For h+x no time-monotonicity is assumed. Its force interval is bounded by the
crossed endpoints
`[-log1p(S_R3(6))-log1p(S_R2(5)), +log1p(S_R3(5))+log1p(S_R2(6))]`.
The h+x component envelope is applied to both separate h and x gates; it is
counted once in the total systematic sum.

![Monotone q interval and force budget comparison](monotone_q_force_envelope.png)

The left panel compares the uniform raw q cap from the existing four-corner
triangle bound and the conditional monotonic route across 50 illustrative
positive force lower bounds. At a fixed force scale, the algebraic q cap is
four times larger; for a uniform joint h+x cap, the crossed-endpoint route
allows twice the old four-corner cap. The middle panel shows one synthetic
corner set and the separate component envelopes. The right panel lays out the
assumption path and keeps the thermal/mixed term nonmonotone.

The deterministic formula cases are `2/2/0/1` (planned/valid/failed/abstained),
with the nonmonotone control `q(5)=0.02, q(6)=0.05` excluded by the theorem
precondition; its negative `delta_q={nonmonotone_q_bias:.8f}` falls outside the
required nonnegative q-bias interval.
The independent positive-spectrum stress draws are `{simulation['planned']}/{simulation['valid']}/{simulation['failed']}/{simulation['abstained']}`;
they check enclosure for one fixed generator and are not coverage or physics
tests. The physical evidence denominator remains `1/0/0/1`.

## Limitations and next gate

This shortcut applies to the forward-q contribution at the T=5 effective
energy. It does not establish that the fitted `U0` from the selected multi-state
GLS equals that estimator; a separate fit-model truncation bound must cover that
transfer. If the transfer-matrix representation, endpoint convention, positive
gaps, or simultaneous q/h+x coverage is not established, keep the existing
four-corner bound or abstain. The diagnostic does not estimate q, h+x, the
positive force scale, statistical coverage or model error. A future reader
integration must compare both routes on the same immutable snapshot, preserve
the original conservative result, bind the spectral-review receipt, and test
that every missing assumption returns `ABSTAIN`.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifacts = sorted(path for path in output_dir.iterdir() if path.is_file())
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps({path.name: sha256(path) for path in artifacts}, indent=2,
                   sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(build(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
