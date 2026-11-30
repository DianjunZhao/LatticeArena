"""Known two-state Markov calibration screen for the adaptive-support Pion IUT."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.pion_projection.bounded_block_risk_markov_varying import (
    time_varying_markov_radius_from_gap_bound,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "bounded_block_risk_iut_adaptive_support_markov_calibration_20261201_v1"
N_BLOCKS = 20_000
N_REPLICATES = 2_500
SEED = 20261202137
DOMAIN = (0.1, 3.0)
SCORE_SCALE_R = 2.9
M_STAR = 1.55
THRESHOLD = 0.05
ALPHA_SCORE = 0.04
ALPHA_ANCHOR = 0.01
ALPHA_TOTAL = 0.05
ANCHOR_SHIFT = 0.002
POST_BURN_IN_TV = 0.005
BURN_IN_BLOCKS = 2
PRE_BURN_IN_TV = 0.02
MISS_PROBABILITY = 0.009
_SOURCES = {
    "diagnostic": Path(__file__),
    "adaptive_iut": TASK_DIR / "bounded_block_risk_iut_adaptive_support.py",
    "markov_bound": TASK_DIR / "bounded_block_risk_markov_varying.py",
    "tests": ROOT / "tests/test_pion_iut_adaptive_support_markov_calibration.py",
}


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _canonical_sha(payload: object) -> str:
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True).encode("ascii")
    return hashlib.sha256(raw).hexdigest()


def _wilson(successes: int, trials: int, z: float = 1.959963984540054) -> tuple[float, float]:
    p = successes / trials
    scale = 1.0 + z * z / trials
    center = (p + z * z / (2.0 * trials)) / scale
    half = z * math.sqrt(p * (1.0 - p) / trials + z * z / (4.0 * trials**2)) / scale
    return center - half, center + half


def _probability_for_mean(mean: float) -> float:
    """At m*=1.55, the score is +/- .25 for the frozen prediction pair."""
    p = (mean + 0.25) / 0.5
    if not 0.0 <= p <= 1.0:
        raise ValueError("requested mean is outside the two-point score support")
    return p


def _simulate_two_state_counts(
    rng: np.random.Generator,
    *,
    means: list[float],
    rho: float,
    blocks: int,
    replicates: int,
    initial_tv: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Draw stationary-transition binary Markov chains from a shifted start.

    State 1 maps to +.25 and state 0 to -.25 at m*. The transition matrix has
    eigenvalue rho. Initial Bernoulli mass is shifted by initial_tv from its
    stationary value, giving exactly that one-dimensional TV distance at the
    first scored block. Burn-in is represented by the analytically supplied
    post-burn-in distance in the scenario metadata.
    """
    p = np.asarray([_probability_for_mean(value) for value in means], dtype=float)
    if not 0.0 <= rho < 1.0 or blocks < 1 or replicates < 1:
        raise ValueError("rho, blocks, or replicates are outside supported bounds")
    initial = p + initial_tv
    if np.any((initial < 0.0) | (initial > 1.0)):
        raise ValueError("initial TV shift leaves Bernoulli probability domain")
    state = rng.random((replicates, len(means))) < initial[None, :]
    first_plus = state[:, 0].copy()
    counts = state.astype(np.int32)
    for _ in range(1, blocks):
        next_probability = np.where(
            state,
            p[None, :] + (1.0 - p[None, :]) * rho,
            p[None, :] * (1.0 - rho),
        )
        state = rng.random(state.shape) < next_probability
        counts += state
    return counts, first_plus


def _target_endpoints(
    first_plus: np.ndarray,
    missed: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    lower = np.where(first_plus, M_STAR - 0.001, M_STAR - 0.002)
    upper = np.where(first_plus, M_STAR + 0.001, M_STAR + 0.002)
    lower[missed] = DOMAIN[0]
    upper[missed] = DOMAIN[0] + 0.1
    return lower, upper


def _route_decisions(
    *,
    counts: np.ndarray,
    first_plus: np.ndarray,
    blocks: int,
    rho: float,
    initial_tv: float,
    miss_probability: float,
    rng: np.random.Generator,
) -> dict[str, Any]:
    reps, n_comparisons = counts.shape
    missed = rng.random(reps) < miss_probability if miss_probability else np.zeros(reps, dtype=bool)
    low, high = _target_endpoints(first_plus, missed)
    gamma_ps = 1.0 - rho * rho
    if not 0.0 < gamma_ps <= 1.0:
        raise ValueError("two-state pseudo-spectral gap must be in (0, 1]")
    stationary_alpha = ALPHA_SCORE - initial_tv
    if stationary_alpha <= 0.0:
        raise ValueError("initial TV spends the whole score alpha")
    radius = time_varying_markov_radius_from_gap_bound(
        blocks=blocks,
        gamma_ps_lower=gamma_ps,
        family=1,
        alpha_stationary=stationary_alpha,
    )["radius"]
    adaptive_pass = np.ones(reps, dtype=bool)
    fixed_pass = np.ones(reps, dtype=bool)
    endpoint_lcb: dict[str, np.ndarray] = {}
    for endpoint_index, target in enumerate((low, high)):
        t = (target - DOMAIN[0]) / (DOMAIN[1] - DOMAIN[0])
        support_m = np.maximum(t * t, (1.0 - t) * (1.0 - t))
        lam = (1.0 + support_m) / 2.0
        plus_score = (
            (target - 3.0) ** 2 - (target - M_STAR) ** 2
        ) / SCORE_SCALE_R**2
        sample_mean = (2.0 * counts / blocks - 1.0) * plus_score[:, None]
        adaptive_lcb = sample_mean - lam[:, None] * (radius + 2.0 * initial_tv) - ANCHOR_SHIFT
        fixed_lcb = sample_mean - radius - 2.0 * initial_tv - ANCHOR_SHIFT
        adaptive_pass &= np.all(adaptive_lcb > THRESHOLD, axis=1)
        fixed_pass &= np.all(fixed_lcb > THRESHOLD, axis=1)
        endpoint_lcb[f"adaptive_endpoint_{endpoint_index}"] = adaptive_lcb
        endpoint_lcb[f"fixed_endpoint_{endpoint_index}"] = fixed_lcb

    results: dict[str, Any] = {}
    for route, passed in (("adaptive", adaptive_pass), ("fixed_support", fixed_pass)):
        successes = int(np.count_nonzero(passed))
        interval = _wilson(successes, reps)
        results[route] = {
            "joint_release_count": successes,
            "joint_release_rate": successes / reps,
            "wilson95": [float(interval[0]), float(interval[1])],
        }
    midpoint_t = (M_STAR - DOMAIN[0]) / (DOMAIN[1] - DOMAIN[0])
    midpoint_m = max(midpoint_t**2, (1.0 - midpoint_t)**2)
    midpoint_lambda = (1.0 + midpoint_m) / 2.0
    finite_plan_decay = (
        (1.0 - rho**blocks) / (blocks * (1.0 - rho)) if rho else 1.0 / blocks
    )
    exact_raw_tv_shift = 0.5 * initial_tv * finite_plan_decay
    exact_normalized_tv_shift = 0.8 * initial_tv * finite_plan_decay
    return {
        "route_results": results,
        "gamma_ps_exact": gamma_ps,
        "stationary_alpha_after_tv": stationary_alpha,
        "gap_radius_unit_support": radius,
        "midpoint_support_M": midpoint_m,
        "midpoint_lambda": midpoint_lambda,
        "midpoint_adaptive_radius": midpoint_lambda * radius,
        "midpoint_adaptive_tv_mean_penalty": 2.0 * midpoint_lambda * initial_tv,
        "fixed_support_tv_mean_penalty": 2.0 * initial_tv,
        "exact_finite_plan_tv_shift_raw_at_m_star": exact_raw_tv_shift,
        "exact_finite_plan_tv_shift_normalized_at_m_star": exact_normalized_tv_shift,
        "worst_case_finite_plan_tv_penalty_raw_at_m_star": (
            2.0 * midpoint_lambda * initial_tv
        ),
        "anchor_common_bias_shift_original_units": ANCHOR_SHIFT,
        "target_coverage": 1.0 - float(missed.mean()),
        "target_miss_count": int(missed.sum()),
        "target_coverage_denominator": {
            "planned": reps,
            "valid_covered": int((~missed).sum()),
            "failed": 0,
            "abstained": 0,
        },
        "block_denominator_per_replicate": {
            "planned": blocks,
            "valid": blocks,
            "failed": 0,
            "abstained": 0,
        },
        "comparison_denominator_per_replicate": {
            "planned": n_comparisons,
            "evaluated": n_comparisons,
            "failed": 0,
            "abstained": 0,
        },
        "endpoint_lcb_for_test": endpoint_lcb,
    }


def _scenario_specs() -> list[dict[str, Any]]:
    return [
        {"name": "one null; gamma_ps=.75; full-coverage data-dependent A*",
         "means": [0.05, 0.20, 0.20], "rho": 0.5, "initial_tv": POST_BURN_IN_TV,
         "miss_probability": 0.0, "kind": "false_release"},
        {"name": "three nulls; gamma_ps=.75; full-coverage data-dependent A*",
         "means": [0.05, 0.05, 0.05], "rho": 0.5, "initial_tv": POST_BURN_IN_TV,
         "miss_probability": 0.0, "kind": "false_release"},
        {"name": "one null; gamma_ps=.75; designed .9% A* miss",
         "means": [0.05, 0.20, 0.20], "rho": 0.5, "initial_tv": POST_BURN_IN_TV,
         "miss_probability": MISS_PROBABILITY, "kind": "false_release"},
        {"name": "near alternative .09; gamma_ps=.75",
         "means": [0.09, 0.09, 0.09], "rho": 0.5, "initial_tv": POST_BURN_IN_TV,
         "miss_probability": 0.0, "kind": "power"},
        {"name": "one null; gamma_ps=1; stationary control",
         "means": [0.05, 0.20, 0.20], "rho": 0.0, "initial_tv": 0.0,
         "miss_probability": 0.0, "kind": "false_release"},
        {"name": "near alternative .09; gamma_ps=1; stationary control",
         "means": [0.09, 0.09, 0.09], "rho": 0.0, "initial_tv": 0.0,
         "miss_probability": 0.0, "kind": "power"},
    ]


def _scenario_result(
    rng: np.random.Generator,
    spec: dict[str, Any],
    *,
    blocks: int,
    replicates: int,
) -> dict[str, Any]:
    counts, first_plus = _simulate_two_state_counts(
        rng,
        means=spec["means"], rho=float(spec["rho"]), blocks=blocks,
        replicates=replicates, initial_tv=float(spec["initial_tv"]),
    )
    result = _route_decisions(
        counts=counts, first_plus=first_plus, blocks=blocks,
        rho=float(spec["rho"]), initial_tv=float(spec["initial_tv"]),
        miss_probability=float(spec["miss_probability"]), rng=rng,
    )
    result.pop("endpoint_lcb_for_test")
    result.update({
        "scenario": spec["name"],
        "kind": spec["kind"],
        "expected_stationary_score_means_at_m_star": spec["means"],
        "rho_transition_eigenvalue": float(spec["rho"]),
        "burn_in_blocks": BURN_IN_BLOCKS if spec["initial_tv"] else 0,
        "pre_burn_in_tv": PRE_BURN_IN_TV if spec["initial_tv"] else 0.0,
        "post_burn_in_tv_bound": float(spec["initial_tv"]),
        "miss_probability_design": float(spec["miss_probability"]),
        "replicates": replicates,
        "planned_blocks_per_replicate": blocks,
    })
    return result


def build(
    output: str | Path = DEFAULT_OUT,
    *,
    blocks: int = N_BLOCKS,
    replicates: int = N_REPLICATES,
    seed: int = SEED,
) -> Path:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite Markov calibration report: {out}")
    if blocks < 1 or replicates < 1:
        raise ValueError("blocks and replicates must be positive integers")
    out.mkdir(parents=True)
    rng = np.random.default_rng(seed)
    scenarios = [
        _scenario_result(rng, spec, blocks=blocks, replicates=replicates)
        for spec in _scenario_specs()
    ]
    block_ids_sha256 = _canonical_sha(list(range(blocks)))
    score_schedule = {
        "prediction_domain": list(DOMAIN),
        "score_scale_R": SCORE_SCALE_R,
        "target_specific_support": "M(t)=max(t^2,(1-t)^2)",
        "affine_map": "z=(s+(1-M)/2)/lambda, lambda=(1+M)/2",
        "failure_score": -1.0,
        "iut_threshold": THRESHOLD,
        "target_interval_rule": "endpoints depend only on first state of comparison 1, unless the designed miss control is selected",
    }
    binding_payload = {
        "schema": "synthetic-pion-iut-score-map-binding-v1",
        "source_sha256": _sha(Path(__file__)),
        "synthetic_config_ids": [f"markov-two-state-scenario-{i:02d}"
                                 for i in range(len(scenarios))],
        "ordered_block_ids_sha256": block_ids_sha256,
        "planned_block_count": blocks,
        "planned_replicate_count_per_config": replicates,
        "seed": seed,
        "score_schedule": score_schedule,
        "score_schedule_sha256": _canonical_sha(score_schedule),
        "scope": "synthetic binding-schema demonstration; caller hashes are not authenticated and this is not a production receipt",
    }
    binding_manifest = {
        "payload": binding_payload,
        "receipt_sha256": _canonical_sha(binding_payload),
        "mutation_check": "changing source SHA, scenario/config IDs, ordered block-ID hash, seed, or score schedule changes receipt SHA",
    }
    (out / "binding_manifest.json").write_text(
        json.dumps(binding_manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    with (out / "scenario_results.csv").open("w", newline="", encoding="utf-8") as stream:
        fields = [
            "scenario", "kind", "route", "joint_release_count", "joint_release_rate",
            "wilson95_low", "wilson95_high", "expected_stationary_score_means_at_m_star",
            "gamma_ps_exact", "gap_radius_unit_support", "midpoint_lambda",
            "midpoint_adaptive_radius", "midpoint_adaptive_tv_mean_penalty",
            "fixed_support_tv_mean_penalty", "exact_finite_plan_tv_shift_raw_at_m_star",
            "exact_finite_plan_tv_shift_normalized_at_m_star",
            "worst_case_finite_plan_tv_penalty_raw_at_m_star",
            "anchor_common_bias_shift_original_units",
            "target_coverage", "target_miss_count", "replicates", "planned_blocks_per_replicate",
            "block_denominators", "comparison_denominators",
        ]
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for scenario in scenarios:
            for route, route_result in scenario["route_results"].items():
                writer.writerow({
                    "scenario": scenario["scenario"], "kind": scenario["kind"],
                    "route": route,
                    "joint_release_count": route_result["joint_release_count"],
                    "joint_release_rate": route_result["joint_release_rate"],
                    "wilson95_low": route_result["wilson95"][0],
                    "wilson95_high": route_result["wilson95"][1],
                    "expected_stationary_score_means_at_m_star": json.dumps(
                        scenario["expected_stationary_score_means_at_m_star"], separators=(",", ":")),
                    "gamma_ps_exact": scenario["gamma_ps_exact"],
                    "gap_radius_unit_support": scenario["gap_radius_unit_support"],
                    "midpoint_lambda": scenario["midpoint_lambda"],
                    "midpoint_adaptive_radius": scenario["midpoint_adaptive_radius"],
                    "midpoint_adaptive_tv_mean_penalty": scenario[
                        "midpoint_adaptive_tv_mean_penalty"],
                    "fixed_support_tv_mean_penalty": scenario[
                        "fixed_support_tv_mean_penalty"],
                    "exact_finite_plan_tv_shift_raw_at_m_star": scenario[
                        "exact_finite_plan_tv_shift_raw_at_m_star"],
                    "exact_finite_plan_tv_shift_normalized_at_m_star": scenario[
                        "exact_finite_plan_tv_shift_normalized_at_m_star"],
                    "worst_case_finite_plan_tv_penalty_raw_at_m_star": scenario[
                        "worst_case_finite_plan_tv_penalty_raw_at_m_star"],
                    "anchor_common_bias_shift_original_units": scenario[
                        "anchor_common_bias_shift_original_units"],
                    "target_coverage": scenario["target_coverage"],
                    "target_miss_count": scenario["target_miss_count"],
                    "replicates": scenario["replicates"],
                    "planned_blocks_per_replicate": scenario["planned_blocks_per_replicate"],
                    "block_denominators": json.dumps(
                        scenario["block_denominator_per_replicate"], sort_keys=True),
                    "comparison_denominators": json.dumps(
                        scenario["comparison_denominator_per_replicate"], sort_keys=True),
                })

    fig, axes = plt.subplots(1, 3, figsize=(15.2, 5.0), constrained_layout=True)
    route_colors = {"adaptive": "#2c73a8", "fixed_support": "#b55d39"}
    for ax, kind, title, ylim, reference_lines in (
        (axes[0], "false_release", "Null joint false release", (0.0, 0.05), (0.04, 0.05)),
        (axes[1], "power", "Joint release on .09 alternative", (0.0, 1.0), ()),
    ):
        selected = ([scenarios[0], scenarios[2], scenarios[4]]
                    if kind == "false_release" else
                    [row for row in scenarios if row["kind"] == kind])
        labels = ["gamma=.75, target covered", "gamma=.75, A* miss", "gamma=1 control"]
        if kind == "power":
            selected = [scenarios[3], scenarios[5]]
            labels = ["gamma=.75, TV=.005", "gamma=1, stationary"]
        x = np.arange(len(selected))
        width = 0.34
        for offset, route in ((-width / 2, "adaptive"), (width / 2, "fixed_support")):
            rates = np.asarray([row["route_results"][route]["joint_release_rate"]
                                for row in selected])
            lows = np.asarray([row["route_results"][route]["wilson95"][0]
                               for row in selected])
            highs = np.asarray([row["route_results"][route]["wilson95"][1]
                                for row in selected])
            ax.bar(x + offset, rates, width, color=route_colors[route], alpha=0.86,
                   yerr=[np.maximum(rates - lows, 0.0),
                         np.maximum(highs - rates, 0.0)], capsize=3, label=route)
        for line in reference_lines:
            ax.axhline(line, color="#48515c" if line == 0.04 else "#236b45",
                       linestyle="--" if line == 0.04 else ":",
                       label=f"alpha={line:.2f}")
        ax.set_xticks(x, labels, rotation=12, ha="right")
        ax.set_ylim(*ylim)
        ax.set_ylabel("empirical probability")
        ax.set_title(title)
        ax.grid(axis="y", alpha=0.2)
        ax.legend(fontsize=8)

    dependent = scenarios[0]
    iid = scenarios[4]
    labels = ["adaptive, gamma=.75", "fixed, gamma=.75", "adaptive, gamma=1", "fixed, gamma=1"]
    costs = [
        dependent["midpoint_adaptive_radius"] + dependent["midpoint_adaptive_tv_mean_penalty"]
        + ANCHOR_SHIFT,
        dependent["gap_radius_unit_support"] + 2 * POST_BURN_IN_TV + ANCHOR_SHIFT,
        iid["midpoint_adaptive_radius"] + ANCHOR_SHIFT,
        iid["gap_radius_unit_support"] + ANCHOR_SHIFT,
    ]
    colors = [route_colors["adaptive"], route_colors["fixed_support"]] * 2
    axes[2].bar(np.arange(len(labels)), costs, color=colors, alpha=0.86)
    axes[2].set_xticks(np.arange(len(labels)), labels, rotation=18, ha="right")
    axes[2].set_ylabel("midpoint penalty in raw-score units")
    axes[2].set_title("Bound penalty: radius + TV + anchor shift")
    axes[2].grid(axis="y", alpha=0.2)
    fig.suptitle(
        f"Two-state Markov screen: N={blocks:,}, replicates={replicates:,}, "
        f"alpha_score={ALPHA_SCORE}, alpha_anchor={ALPHA_ANCHOR}", fontsize=12,
    )
    fig.savefig(out / "markov_null_power_and_penalties.png", dpi=170)
    plt.close(fig)

    protocol = {
        "schema": "pion-adaptive-support-markov-calibration-v1",
        "seed": seed,
        "planned_blocks_per_replicate": blocks,
        "planned_replicates_per_scenario": replicates,
        "alpha": {"score": ALPHA_SCORE, "anchor": ALPHA_ANCHOR, "total": ALPHA_TOTAL},
        "target_domain": list(DOMAIN),
        "fixed_target": M_STAR,
        "score_pair_at_target": "(reference,candidate)=(3.0,1.55) gives +0.25; reverse gives -0.25",
        "chain": "reversible two-state Bernoulli chain with transition eigenvalue rho; exact gamma_ps=1-rho^2 for rho in [0,1)",
        "initial_law": "shift stationary Bernoulli probability by delta0=0.02, run B=2 transitions with rho=.5, and start scored chain at exact post-burn-in TV delta=.005; stationary controls use delta=0",
        "target_set": "A* endpoints depend on first state of comparison 1; covered intervals contain m*=1.55; negative control moves A* to [0.1,0.2] with probability .009",
        "adaptive_score_map": "M(t)=max(t^2,(1-t)^2), lambda=(1+M)/2, z=(s+(1-M)/2)/lambda; failed blocks remain -1",
        "lcb": "adaptive mean(s)-lambda*(radius+2*TV)-anchor_shift; fixed mean(s)-radius-2*TV-anchor_shift",
        "anchor_shift": ANCHOR_SHIFT,
        "binding_manifest": "binding_manifest.json",
        "source_config_block_binding": "canonical receipt binds source SHA, synthetic scenario/config IDs, ordered block-ID hash, plan counts, RNG seed, and score-map schedule hash; this is a schema demonstration only",
        "route": "gap-only Eq. (3.26), family=1 at each fixed target, stationary alpha=alpha_score-TV; this is a synthetic method screen, not a calibrated physics route",
        "scope": "IID-vs-Markov null/power, one/three null components, data-dependent target set, target-coverage miss control, TV shift arithmetic; no gauge or production inputs",
        "source_hashes_file": "source_hashes.json",
    }
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n",
                                         encoding="utf-8")
    (out / "summary.json").write_text(json.dumps({
        "protocol": protocol,
        "scenarios": [{key: value for key, value in row.items()
                       if key != "endpoint_lcb_for_test"} for row in scenarios],
        "global_denominators": {
            "scenario_cells": {"planned": len(scenarios), "valid": len(scenarios),
                                "failed": 0, "abstained": 0},
            "scenario_replicates": {
                "planned": len(scenarios) * replicates,
                "valid": len(scenarios) * replicates,
                "failed": 0, "abstained": 0,
            },
            "physical_score": {"planned": 0, "valid": 0, "failed": 0, "abstained": 0},
        },
        "interpretation": "synthetic two-state Markov calibration only; empirical rates do not certify theorem assumptions or physical coverage",
    }, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    sources = {name: {"path": str(path.relative_to(ROOT)), "sha256": _sha(path)}
               for name, path in _SOURCES.items()}
    (out / "source_hashes.json").write_text(json.dumps(sources, indent=2, sort_keys=True) + "\n",
                                             encoding="utf-8")
    artifacts = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                 for path in sorted(out.iterdir()) if path.is_file()}
    (out / "artifact_hashes.json").write_text(json.dumps(artifacts, indent=2, sort_keys=True) + "\n",
                                               encoding="utf-8")

    readme = f"""# Target-adaptive IUT: two-state Markov calibration screen

This synthetic two-state Markov calibration screen tests the CPU prototype under six scenarios. It does not read gauge, propagator, anchor, validation, or sealed inputs and does not create a physical score.

![False release, power, and penalty decomposition](markov_null_power_and_penalties.png)

## Frozen construction

- `{blocks:,}` planned blocks and `{replicates:,}` replicates per scenario; seed `{seed}`.
- Each comparison is a reversible two-state chain. At the fixed target `m*=1.55`, its score is `+0.25` or `-0.25`; stationary probabilities set the requested null means `.05` or alternative mean `.09`.
- The transition eigenvalue is `rho=.5`, giving exact `gamma_ps=1-rho^2=.75`; `rho=0` is an IID control. For the nonstationary cells, a pre-burn-in TV displacement `.02` after two transitions contracts to the scored-path bound `.005`.
- `A*` is selected using the first state of the first comparison. Covered intervals contain `m*`; the negative control deliberately moves it to `[.1,.2]` with probability `.009`.
- The pointwise alpha ledger is `.04` score plus `.01` anchor; with post-burn-in TV `.005`, stationary alpha is `.035` for a family-one fixed-target test. The common-bias shift `.002` and the finite-plan mean penalty `2*TV` stay in original score units.
- At `m*`, the transformed scores are `{0.2,1.0}` for the two states. Therefore the exact synthetic nonstationary finite-plan mean shift is `0.8*TV*(1-rho^N)/(N*(1-rho))` on the transformed scale; the report compares it with the conservative `2*TV` bound (mapped back by `lambda` for raw scores). `binding_manifest.json` canonically binds source SHA, scenario/config IDs, ordered block-ID hash, seed, and the score schedule; this checks schema sensitivity only, not receipt authenticity.

## Decision rule

At each target endpoint, the adaptive route uses

```text
M(t)=max(t^2,(1-t)^2), lambda=(1+M)/2
z=(s+(1-M)/2)/lambda; failed planned blocks remain -1
LCB_adaptive = mean(s) - lambda*(radius + 2*TV) - C
LCB_fixed    = mean(s) - radius - 2*TV - C
```

The target interval is released only when all three comparator decisions pass at both endpoints. Since the raw-score LCB is concave in the target, endpoint checks implement the prototype's interval decision. The target-set coverage probability is recorded separately; the miss negative control illustrates how an uncovered target can permit release without contradicting the pointwise score bound.

## Interpretation and limits

`scenario_results.csv` records Wilson 95% Monte Carlo intervals, target-set coverage counts, the exact two-state gap, the Markov radius, adaptive/fixed penalties, exact versus worst-case finite-plan TV shifts, and planned/valid/failed/abstained denominators. `summary.json` stores the full row-level result. The rates are a finite synthetic screen, not proof that a real block chain has the stated gap, burn-in TV, fixed score schedule, or target-set coverage. Even a passing null screen would not certify the route. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs stay closed.

Text flow: `known two-state transition matrix + fixed score maps -> exact gap / initial TV -> Eq. (3.26) family-one LCB -> adaptive and fixed endpoint IUT -> Monte Carlo false-release/power + target coverage -> synthetic diagnostic only`.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                 for path in sorted(out.iterdir()) if path.is_file() and path.name != "artifact_hashes.json"}
    (out / "artifact_hashes.json").write_text(json.dumps(artifacts, indent=2, sort_keys=True) + "\n",
                                               encoding="utf-8")
    return out


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--blocks", type=int, default=N_BLOCKS)
    parser.add_argument("--replicates", type=int, default=N_REPLICATES)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    print(build(args.output, blocks=args.blocks, replicates=args.replicates, seed=args.seed))
