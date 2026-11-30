"""Finite-state CPU calibration screen for D06's TV-aware Markov reader.

The chain and score maps are synthetic, fully specified, and unrelated to
solver or lattice data. The script checks simultaneous lower-bound coverage
and the strict r_star release rule under a known nonreversible macroblock
chain with a nonstationary initial law.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import shutil
import sys
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tasks.optimize_gaussian.bounded_block_risk import ARMS, R_STAR
from tasks.optimize_gaussian.bounded_block_risk_markov import (
    bounded_block_risk_markov_decision,
)


DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/d06_markov_tv_coverage_20261130_v1"
P = np.asarray([
    [0.1, 0.7, 0.2],
    [0.2, 0.1, 0.7],
    [0.7, 0.2, 0.1],
], dtype=float)
PI = np.full(3, 1.0 / 3.0)
INITIAL_TV = 0.01
NU = np.asarray([PI[0] + INITIAL_TV, PI[1] - INITIAL_TV, PI[2]])
GAMMA_PS = 0.69
ALPHA_TOTAL = 0.05
N_BLOCKS = 5_000
N_PATHS = 2_000
SEED = 20261130


def score_maps() -> dict[str, np.ndarray]:
    """Return boundary-null and strong-effect loss maps over three states."""
    trainable = np.asarray([0.2, 0.3, 0.4], dtype=float)
    boundary_comparator = R_STAR * trainable
    boundary = np.column_stack((
        trainable, boundary_comparator, boundary_comparator,
    ))
    strong = np.column_stack((
        trainable,
        np.full(3, 0.65),
        np.full(3, 0.70),
    ))
    return {
        "threshold_boundary": boundary,
        "strong_effect": strong,
    }


def known_chain_contract() -> dict[str, Any]:
    """Summarize analytically known stationarity, TV, and pseudo-gap facts."""
    eigenvalues = np.linalg.eigvals(P)
    nontrivial = sorted((abs(value) ** 2 for value in eigenvalues), reverse=True)[1:]
    q = float(max(nontrivial))
    candidates = [(1.0 - q**k) / k for k in range(1, 129)]
    gamma = max(candidates)
    return {
        "transition_matrix": P.tolist(),
        "stationary_distribution": PI.tolist(),
        "reversible": bool(np.allclose(PI[:, None] * P,
                                       PI[None, :] * P.T)),
        "nontrivial_squared_singular_value": q,
        "gamma_ps": gamma,
        "gamma_ps_lower_used": GAMMA_PS,
        "gamma_ps_supremum_at_k": int(np.argmax(candidates) + 1),
        "gamma_ps_argument": (
            "P is normal circulant; the nontrivial eigenvalues have squared "
            "modulus 0.31, so gamma_ps=sup_k(1-0.31^k)/k=0.69 at k=1"
        ),
        "first_saved_state_law": NU.tolist(),
        "first_saved_state_tv_exact": 0.5 * float(np.abs(NU - PI).sum()),
        "initial_law_tv_bound_used": INITIAL_TV,
        "macroblock_interpretation": (
            "one Markov state is one nonoverlapping five-configuration scored block"
        ),
    }


def _simulate_paths(*, n_paths: int, n_blocks: int, seed: int) -> np.ndarray:
    if (isinstance(n_paths, bool) or not isinstance(n_paths, int) or n_paths < 1
            or isinstance(n_blocks, bool) or not isinstance(n_blocks, int) or n_blocks < 1
            or isinstance(seed, bool) or not isinstance(seed, int) or seed < 0):
        raise ValueError("n_paths, n_blocks, and seed must be nonnegative integers")
    rng = np.random.default_rng(seed)
    paths = np.empty((n_paths, n_blocks), dtype=np.uint8)
    paths[:, 0] = rng.choice(3, size=n_paths, p=NU)
    for index in range(1, n_blocks):
        previous = paths[:, index - 1]
        draws = rng.random(n_paths)
        following = previous.copy()
        forward = (draws >= 0.1) & (draws < 0.8)
        backward = draws >= 0.8
        following[forward] = (previous[forward] + 1) % 3
        following[backward] = (previous[backward] + 2) % 3
        paths[:, index] = following
    return paths


def _wilson_interval(successes: int, trials: int) -> list[float]:
    if trials < 1 or not 0 <= successes <= trials:
        raise ValueError("Wilson interval needs 0 <= successes <= positive trials")
    z = 1.959963984540054
    proportion = successes / trials
    denominator = 1.0 + z * z / trials
    center = (proportion + z * z / (2.0 * trials)) / denominator
    half = (z / denominator) * math.sqrt(
        proportion * (1.0 - proportion) / trials + z * z / (4.0 * trials * trials)
    )
    return [
        min(proportion, max(0.0, center - half)),
        max(proportion, min(1.0, center + half)),
    ]


def simulate(*, n_paths: int = N_PATHS, n_blocks: int = N_BLOCKS,
             seed: int = SEED) -> dict[str, Any]:
    maps = score_maps()
    if any(np.any(values < 0.0) or np.any(values > 1.0) for values in maps.values()):
        raise ValueError("synthetic arm loss maps must lie in [0, 1]")
    paths = _simulate_paths(n_paths=n_paths, n_blocks=n_blocks, seed=seed)
    scenario_accumulators: dict[str, dict[str, Any]] = {}
    replicate_rows: list[dict[str, Any]] = []

    for scenario, state_scores in maps.items():
        true_arm_means = PI @ state_scores
        true_contrasts = {
            arm: float(true_arm_means[index] - R_STAR * true_arm_means[0])
            for index, arm in ((1, ARMS[1]), (2, ARMS[2]))
        }
        covered = 0
        released = 0
        abstained = 0
        for path_index, state_path in enumerate(paths):
            scores = state_scores[state_path]
            result = bounded_block_risk_markov_decision(
                scores,
                gamma_ps_lower=GAMMA_PS,
                tv_bound_after_burn_in=INITIAL_TV,
                burn_in_blocks=0,
                alpha_total=ALPHA_TOTAL,
            )
            lower_w = float(result["bounds"]["trainable_w_mean"]["lower_bound"])
            lower_contrasts = {
                arm: float(result["comparisons"][arm]["lower_bound"])
                for arm in (ARMS[1], ARMS[2])
            }
            is_covered = (
                lower_w <= float(true_arm_means[0])
                and all(lower_contrasts[arm] <= true_contrasts[arm]
                        for arm in lower_contrasts)
            )
            is_released = result["status"] == "CONDITIONAL_MARKOV_PASS_BOTH_COMPARISONS"
            is_abstained = result["decision_denominators"]["abstained"] == 1
            covered += int(is_covered)
            released += int(is_released)
            abstained += int(is_abstained)
            replicate_rows.append({
                "scenario": scenario,
                "path_index": path_index,
                "simultaneous_lower_bound_coverage": int(is_covered),
                "conditional_release": int(is_released),
                "abstained": int(is_abstained),
                "decision_status": result["status"],
                "true_trainable_w_mean": float(true_arm_means[0]),
                "true_slsqp_contrast": true_contrasts[ARMS[1]],
                "true_chebyshev_contrast": true_contrasts[ARMS[2]],
                "lower_trainable_w_mean": lower_w,
                "lower_slsqp_contrast": lower_contrasts[ARMS[1]],
                "lower_chebyshev_contrast": lower_contrasts[ARMS[2]],
            })

        coverage_interval = _wilson_interval(covered, n_paths)
        release_interval = _wilson_interval(released, n_paths)
        scenario_accumulators[scenario] = {
            "true_arm_means": [float(value) for value in true_arm_means],
            "true_contrasts": true_contrasts,
            "denominators": {
                "planned_paths": n_paths,
                "valid_paths": n_paths - abstained,
                "failed_paths": 0,
                "abstained_paths": abstained,
                "planned_scored_blocks": n_paths * n_blocks,
                "valid_scored_blocks": n_paths * n_blocks,
                "failed_scored_blocks": 0,
                "abstained_scored_blocks": 0,
            },
            "simultaneous_lower_bound_coverage": {
                "successes": covered,
                "trials": n_paths,
                "estimate": covered / n_paths,
                "wilson_95": coverage_interval,
            },
            "conditional_release_rate": {
                "releases": released,
                "trials": n_paths,
                "estimate": released / n_paths,
                "wilson_95": release_interval,
                "interpretation": (
                    "false-release rate at the threshold boundary"
                    if scenario == "threshold_boundary"
                    else "conditional power at this strong synthetic effect"
                ),
            },
        }

    return {
        "schema": "optimize-d06-markov-tv-calibration-screen-v1",
        "status": "SYNTHETIC_MARKOV_CALIBRATION_SCREEN_ONLY",
        "estimand": "bounded paired-macroblock block-risk with r_star=10/9",
        "comparison_order": list(ARMS),
        "n_paths": n_paths,
        "n_blocks_per_path": n_blocks,
        "random_seed": seed,
        "chain": known_chain_contract(),
        "alpha_total": ALPHA_TOTAL,
        "family_event_count": 3,
        "tv_payment": "one full-path TV cost for the joint three-event family",
        "alpha_stationary": ALPHA_TOTAL - INITIAL_TV,
        "alpha_per_event": (ALPHA_TOTAL - INITIAL_TV) / 3,
        "score_maps_by_state": {
            name: values.tolist() for name, values in maps.items()
        },
        "scenario_results": scenario_accumulators,
        "aggregate_denominators": {
            "planned": 2 * n_paths,
            "valid": sum(item["denominators"]["valid_paths"]
                         for item in scenario_accumulators.values()),
            "failed": 0,
            "abstained": sum(item["denominators"]["abstained_paths"]
                             for item in scenario_accumulators.values()),
        },
        "physical_score": None,
        "certified": False,
        "data_access": "none; deterministic synthetic finite-state Markov paths only",
        "gpu_quda": False,
        "sealed_inputs_accessed": False,
        "replicate_rows": replicate_rows,
    }


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError("refusing to write an empty CSV")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _plot(summary: dict[str, Any], path: Path) -> None:
    labels = ["Threshold boundary", "Strong effect"]
    scenarios = ["threshold_boundary", "strong_effect"]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), constrained_layout=True)
    for axis, metric, title, reference in (
        (axes[0], "simultaneous_lower_bound_coverage", "Joint lower-bound coverage", 0.95),
        (axes[1], "conditional_release_rate", "Conditional release rate", None),
    ):
        for position, (label, scenario) in enumerate(zip(labels, scenarios)):
            details = summary["scenario_results"][scenario][metric]
            low, high = details["wilson_95"]
            estimate = details["estimate"]
            axis.errorbar(
                position, estimate,
                yerr=[[estimate - low], [high - estimate]],
                fmt="o", capsize=5, markersize=7, label=label,
            )
        if reference is not None:
            axis.axhline(reference, color="#bd3b32", linestyle="--",
                         label="nominal 95% lower-bound coverage")
        elif axis is axes[1]:
            axis.axhline(0.05, color="#bd3b32", linestyle="--",
                         label="5% boundary false-release ceiling")
        axis.set_xticks(range(len(labels)), labels)
        axis.set_ylim(-0.03, 1.03)
        axis.set_ylabel("fraction of independent paths")
        axis.set_title(title)
        axis.grid(axis="y", alpha=0.25)
        axis.legend(fontsize=8, loc="best")
    fig.suptitle("D06 TV-aware Markov reader: known finite-state synthetic chain")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def run(output: Path, *, n_paths: int = N_PATHS,
        n_blocks: int = N_BLOCKS, seed: int = SEED) -> dict[str, Any]:
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing output: {output}")
    output.mkdir(parents=True)
    result = simulate(n_paths=n_paths, n_blocks=n_blocks, seed=seed)
    replicate_rows = result.pop("replicate_rows")
    source_files = [
        Path(__file__).resolve(),
        Path(__file__).with_name("bounded_block_risk_markov.py").resolve(),
        Path(__file__).with_name("bounded_block_risk.py").resolve(),
        ROOT / "core/numerics.py",
    ]
    result["source_hashes"] = {
        file.relative_to(ROOT).as_posix(): _sha256(file)
        for file in source_files
    }
    (output / "protocol.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    summary_rows = []
    for scenario, details in result["scenario_results"].items():
        summary_rows.append({
            "scenario": scenario,
            "planned_paths": details["denominators"]["planned_paths"],
            "valid_paths": details["denominators"]["valid_paths"],
            "failed_paths": details["denominators"]["failed_paths"],
            "abstained_paths": details["denominators"]["abstained_paths"],
            "simultaneous_coverage_count": details[
                "simultaneous_lower_bound_coverage"]["successes"],
            "simultaneous_coverage": details[
                "simultaneous_lower_bound_coverage"]["estimate"],
            "coverage_wilson_95_low": details[
                "simultaneous_lower_bound_coverage"]["wilson_95"][0],
            "coverage_wilson_95_high": details[
                "simultaneous_lower_bound_coverage"]["wilson_95"][1],
            "conditional_releases": details["conditional_release_rate"]["releases"],
            "release_rate": details["conditional_release_rate"]["estimate"],
            "release_wilson_95_low": details["conditional_release_rate"]["wilson_95"][0],
            "release_wilson_95_high": details["conditional_release_rate"]["wilson_95"][1],
            "true_trainable_w_mean": details["true_arm_means"][0],
            "true_slsqp_contrast": details["true_contrasts"][ARMS[1]],
            "true_chebyshev_contrast": details["true_contrasts"][ARMS[2]],
        })
    (output / "summary.json").write_text(
        json.dumps({key: value for key, value in result.items()
                    if key not in {"scenario_results", "source_hashes"}},
                   indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    _write_csv(output / "summary.csv", summary_rows)
    _write_csv(output / "replicate_results.csv", replicate_rows)
    _plot(result, output / "coverage_and_release.png")

    snapshot = output / "source_snapshot"
    snapshot.mkdir()
    for source_file in source_files:
        relative = source_file.relative_to(ROOT)
        destination = snapshot / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source_file, destination)
    source_manifest = {
        source_file.relative_to(ROOT).as_posix(): _sha256(
            snapshot / source_file.relative_to(ROOT)
        )
        for source_file in source_files
    }
    (output / "source_snapshot_hashes.json").write_text(
        json.dumps(source_manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    summary_text = "\n".join(
        f"- `{row['scenario']}`: joint coverage `"
        f"{row['simultaneous_coverage_count']}/{row['planned_paths']}` "
        f"({row['simultaneous_coverage']:.4f}), 95% Wilson MC interval `"
        f"[{row['coverage_wilson_95_low']:.4f}, {row['coverage_wilson_95_high']:.4f}]`; "
        f"conditional releases `{row['conditional_releases']}/{row['planned_paths']}` "
        f"({row['release_rate']:.4f})."
        for row in summary_rows
    )
    readme = f"""# D06 TV-aware Markov calibration screen

**Synthetic method screen only.** No solver, lattice, production, GPU/QUDA or sealed data were accessed. `physical_score=null`; this does not supply D06 macroblock, training-independence or authorization receipts.

## Exact chain and score design

The macroblock chain is the nonreversible three-state circulant kernel

```text
P = [[0.1, 0.7, 0.2],
     [0.2, 0.1, 0.7],
     [0.7, 0.2, 0.1]],     pi = (1/3, 1/3, 1/3).
```

Its two nontrivial eigenvalues have squared modulus `0.31`; hence `gamma_ps = sup_k (1-0.31^k)/k = 0.69`, attained at `k=1`. The first scored block is drawn from `nu=(pi_0+0.01, pi_1-0.01, pi_2)`, giving the exact input-law TV bound `delta_0=0.01`. Each state represents one nonoverlapping five-configuration macroblock. The three loss scores are deterministic functions of the state and lie in `[0,1]`.

Two frozen panels use the same state paths. In `threshold_boundary`, both comparator risks equal `(10/9) R_W`, so true paired contrasts are zero and any simultaneous lower-bound release is a boundary false release. In `strong_effect`, SLSQP and degree-4 Chebyshev losses are `0.65` and `0.70` in every state while `R_W=0.30`. The reader spends `delta_0` once against its joint event, leaving `alpha_stationary=0.04` and `alpha_per_event=0.04/3` for the positive shared-W denominator and two contrasts.

## Results and denominators

For each panel, the run planned `{n_paths}` independent paths of `{n_blocks}` scored macroblocks; its report counts are:

{summary_text}

Across both panels, path decisions have planned/valid/failed/abstained=`{result['aggregate_denominators']['planned']}/{result['aggregate_denominators']['valid']}/{result['aggregate_denominators']['failed']}/{result['aggregate_denominators']['abstained']}`. Scored blocks per panel are planned/valid/failed/abstained=`{n_paths*n_blocks}/{n_paths*n_blocks}/0/0`. Wilson intervals quantify only the Monte Carlo error of this simulation, not confidence intervals for a physical solver risk.

![Coverage and release-rate diagnostic](coverage_and_release.png)

Text flow: `exact nonreversible macroblock P/pi -> known gamma_ps=0.69 -> initial law with TV=0.01 -> shared 5-configuration block score maps -> current Markov reader (1 TV payment, 3-event alpha split) -> simultaneous lower-bound coverage + boundary false-release / strong-effect release rates`. The Markov theorem is conditional on its exact-chain assumptions; this finite-state screen tests one DGP and does not prove coverage for HMC, optimizer randomness, or the real D06 pipeline.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")

    all_artifacts = sorted(file for file in output.rglob("*")
                           if file.is_file() and file.name != "artifact_hashes.json")
    artifact_hashes = {
        file.relative_to(output).as_posix(): _sha256(file)
        for file in all_artifacts
    }
    (output / "artifact_hashes.json").write_text(
        json.dumps(artifact_hashes, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return {
        "output": str(output),
        "aggregate_denominators": result["aggregate_denominators"],
        "scenario_results": result["scenario_results"],
        "physical_score": None,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--paths", type=int, default=N_PATHS)
    parser.add_argument("--blocks", type=int, default=N_BLOCKS)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    print(json.dumps(run(args.output, n_paths=args.paths,
                         n_blocks=args.blocks, seed=args.seed), indent=2))


if __name__ == "__main__":
    main()
