"""Known-spectrum CPU stress controls for the finite-reference score envelope."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.pion_projection.robust_score import finite_reference_ratio_envelope
from tasks.pion_projection.statistics import bootstrap_indices, risk, shape


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/pion_projection/robust_score_known_spectrum_cpu_20261203_v1"
REFERENCE_MASSES = (0.30, 0.35, 0.45, 0.50, 0.55, 0.60)
REFERENCE_IDS = tuple(f"m={mass:.2f}" for mass in REFERENCE_MASSES)
CANDIDATES = ("local", "candidate")
EXCITED_MASS = 0.90
N_BLOCKS = 32
N_BOOTSTRAPS = 32
N_PANELS = 128
SEED = 20261204
SOURCE_PATHS = (
    "tasks/pion_projection/statistics.py",
    "tasks/pion_projection/robust_score.py",
    "tasks/pion_projection/robust_score_known_spectrum_diagnostic.py",
    "tests/test_pion_robust_score_known_spectrum.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _config() -> dict:
    return {
        "geometry": [16, 16, 16, 16],
        "amplitude_window": [5, 6, 7, 8],
        "score_window": [1, 2, 3, 4],
        "covariance_shrinkage": 0.25,
        "amplitude_z_min": 5.0,
    }


def _excited_ratio_for_cancellation(ground_mass: float, time: int) -> float:
    return -float(shape(ground_mass, [time])[0] / shape(EXCITED_MASS, [time])[0])


def _cases() -> list[dict]:
    return [
        {"case_id": "true_mass_inside_F0", "ground_mass": 0.40,
         "local_excited_ratio": 0.005, "candidate_excited_ratio": 0.05},
        {"case_id": "true_mass_on_F0_boundary", "ground_mass": 0.30,
         "local_excited_ratio": 0.005, "candidate_excited_ratio": 0.05},
        {"case_id": "true_mass_outside_F0", "ground_mass": 0.70,
         "local_excited_ratio": 0.005, "candidate_excited_ratio": 0.05},
        {"case_id": "signed_excited_cancellation_at_t2", "ground_mass": 0.40,
         "local_excited_ratio": 0.005,
         "candidate_excited_ratio": _excited_ratio_for_cancellation(0.40, 2)},
    ]


def _panel_risks(case: dict, panel: int) -> np.ndarray:
    rng = np.random.default_rng(SEED + 1009 * panel + 100_003 * _cases().index(case))
    times = np.arange(17)
    noise = rng.normal(0.0, 1e-5, size=(N_BLOCKS, len(times)))
    block_indices = bootstrap_indices(N_BLOCKS, N_BOOTSTRAPS, seed=SEED + 97 * panel)
    result = np.empty((len(REFERENCE_MASSES), 2), dtype=np.float64)
    for reference_index, reference_mass in enumerate(REFERENCE_MASSES):
        for candidate_index, key in enumerate(("local_excited_ratio", "candidate_excited_ratio")):
            signal = (
                shape(case["ground_mass"], times)
                + case[key] * shape(EXCITED_MASS, times)
            )
            blocks = signal[None, None, :] + noise[:, None, :]
            value = risk(
                blocks, [1.0], reference_mass,
                np.full(N_BOOTSTRAPS, reference_mass), block_indices, _config(),
                require_valid=True,
            )
            result[reference_index, candidate_index] = value["risk"]
    return result


def _low_overlap_failure() -> dict:
    times = np.arange(17)
    rng = np.random.default_rng(SEED + 999_983)
    noise = rng.normal(0.0, 1e-4, size=(N_BLOCKS, len(times)))
    blocks = 1e-8 * shape(0.40, times)[None, None, :] + noise[:, None, :]
    indices = bootstrap_indices(N_BLOCKS, N_BOOTSTRAPS, seed=SEED + 81)
    try:
        risk(
            blocks, [1.0], 0.40, np.full(N_BOOTSTRAPS, 0.40), indices,
            _config(), require_valid=True,
        )
    except ValueError as exc:
        return {
            "planned": 1, "valid": 0, "failed": 1, "abstained": 0,
            "failure_reason": str(exc),
        }
    return {
        "planned": 1, "valid": 1, "failed": 0, "abstained": 0,
        "failure_reason": None,
    }


def run(out_dir: Path = DEFAULT_OUT) -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite known-spectrum report: {out_dir}")
    cases = _cases()
    case_results = {}
    per_case_panels = {}
    for case in cases:
        panel_risks = np.stack([_panel_risks(case, index) for index in range(N_PANELS)])
        risk_draws = np.transpose(panel_risks, (1, 0, 2))
        score = finite_reference_ratio_envelope(
            REFERENCE_IDS, CANDIDATES, risk_draws,
            baseline="local", alpha_reference=0.01, alpha_score=0.04,
            total_alpha=0.05,
        )
        if score["status"] != "DIAGNOSTIC_ENVELOPE_COMPUTED":
            raise RuntimeError(f"known-spectrum score reduction failed for {case['case_id']}: {score}")
        ratios = [
            item["risk_ratio_draw_median"]
            for item in score["candidates"]["candidate"]["per_reference"]
        ]
        case_results[case["case_id"]] = {
            "ground_mass": case["ground_mass"],
            "excited_mass": EXCITED_MASS,
            "local_excited_ratio": case["local_excited_ratio"],
            "candidate_excited_ratio": case["candidate_excited_ratio"],
            "score_status": score["candidates"]["candidate"]["status"],
            "robust_risk_ratio_envelope": score["candidates"]["candidate"]["robust_risk_ratio_envelope"],
            "per_reference": score["candidates"]["candidate"]["per_reference"],
            "all_baseline_comparisons_decisive": score["all_baseline_comparisons_decisive"],
            "oracle_correlation_at_t2": (
                float(shape(case["ground_mass"], [2])[0]
                      + case["candidate_excited_ratio"] * shape(EXCITED_MASS, [2])[0])
                if case["case_id"] == "signed_excited_cancellation_at_t2" else None
            ),
            "oracle_point_ratio_by_reference": ratios,
            "physical_score": None,
        }
        per_case_panels[case["case_id"]] = panel_risks

    out_dir.mkdir(parents=True, exist_ok=False)
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.1), sharex=True, sharey=True)
    axes = axes.ravel()
    for axis, case in zip(axes, cases):
        item = case_results[case["case_id"]]
        rows = item["per_reference"]
        medians = np.asarray([row["risk_ratio_draw_median"] for row in rows]) * 100.0
        lower = np.asarray([row["simultaneous_ratio_interval"][0] for row in rows]) * 100.0
        upper = np.asarray([row["simultaneous_ratio_interval"][1] for row in rows]) * 100.0
        axis.axvspan(0.30, 0.60, color="#CBD5E0", alpha=0.25, label="declared synthetic F0 domain")
        axis.axhline(100.0, color="#9B2C2C", linestyle="--", linewidth=1.1, label="equal risk = score 100")
        axis.errorbar(
            REFERENCE_MASSES, medians,
            yerr=np.vstack((medians - lower, upper - medians)),
            fmt="o-", capsize=3, markersize=4, color="#176B78",
            label="paired panel median + Bonferroni interval",
        )
        axis.axvline(case["ground_mass"], color="#805AD5", linestyle=":", linewidth=1.1,
                     label="known true ground mass")
        axis.set_yscale("log")
        axis.grid(True, which="both", alpha=0.18)
        axis.set_title(
            f"{case['case_id']}\n"
            f"F0 envelope={100*item['robust_risk_ratio_envelope'][0]:.2f}–"
            f"{100*item['robust_risk_ratio_envelope'][1]:.2f}"
        )
    for axis in axes[2:]:
        axis.set_xlabel("reference mass m (finite sensitivity grid)")
    for axis in axes[::2]:
        axis.set_ylabel("100 × risk(local) / risk(candidate)")
    axes[0].legend(fontsize=7, loc="best")
    fig.suptitle("Known-spectrum finite-reference score stress tests", y=1.01)
    fig.tight_layout()
    fig.savefig(out_dir / "known_spectrum_reference_scores.png", dpi=170, bbox_inches="tight")
    plt.close(fig)

    low_overlap = _low_overlap_failure()
    summary = {
        "schema": "pion-known-spectrum-finite-reference-diagnostic-v1",
        "classification": "SYNTHETIC_KNOWN_SPECTRUM_AND_PANEL_STRESS_ONLY",
        "certified": False,
        "physical_score": None,
        "seed": SEED,
        "model": "C(t)=A0*f(m0,t)+A1*f(m1,t), f(m,t)=exp(-m*t)+exp(-m*(16-t))",
        "reference_family": {
            "synthetic_F0_mass_domain": [0.30, 0.60],
            "mass_grid": list(REFERENCE_MASSES),
            "continuous_family_coverage": False,
        },
        "risk_contract": {
            "estimator": "tasks.pion_projection.statistics.risk",
            "amplitude_window": _config()["amplitude_window"],
            "score_window": _config()["score_window"],
            "block_count_per_panel": N_BLOCKS,
            "bootstrap_rows_per_panel": N_BOOTSTRAPS,
            "independent_synthetic_panels": N_PANELS,
            "panel_noise": "independent Gaussian time-vector perturbations; no Markov dependence",
        },
        "case_results": case_results,
        "oracle_case_denominator": {
            "planned": len(cases), "valid": len(case_results), "failed": 0,
            "abstained": len(cases) - len(case_results),
        },
        "reference_cell_denominator": {
            "planned": len(cases) * len(REFERENCE_MASSES),
            "valid": len(cases) * len(REFERENCE_MASSES), "failed": 0, "abstained": 0,
        },
        "score_panel_replica_denominator": {
            "planned": len(cases) * len(REFERENCE_MASSES) * N_PANELS,
            "valid": len(cases) * len(REFERENCE_MASSES) * N_PANELS,
            "failed": 0, "abstained": 0,
            "unit": "known spectrum x reference point x independent synthetic panel",
        },
        "low_overlap_failure_denominator": low_overlap,
        "text_flow": (
            "known two-state spectrum -> generate paired block panels -> run production risk() per reference point "
            "-> finite-family score envelope -> preserve inside/boundary/outside and signed-cancellation cases "
            "-> near-zero-overlap fit failure remains failed"
        ),
        "limitations": [
            "F0 is a six-point sensitivity grid, not a simultaneous continuous confidence set",
            "independent Gaussian panels are not a Markov/dependence calibration",
            "the score reducer intervals demonstrate the pipeline but do not certify frequentist coverage",
            "the script does not recompute PP/A4P from a trusted source snapshot or change v1 evaluation",
            "no physical, validation, or sealed data were read",
        ],
        "source_paths": list(SOURCE_PATHS),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    protocol = {
        "schema": "pion-known-spectrum-finite-reference-protocol-v1",
        "seed": SEED,
        "reference_masses": list(REFERENCE_MASSES),
        "synthetic_F0_domain": [0.30, 0.60],
        "true_ground_masses": [case["ground_mass"] for case in cases],
        "excited_mass": EXCITED_MASS,
        "excited_overlap_ratios": [
            {"case_id": case["case_id"], "local": case["local_excited_ratio"],
             "candidate": case["candidate_excited_ratio"]}
            for case in cases
        ],
        "N_blocks": N_BLOCKS,
        "N_bootstraps": N_BOOTSTRAPS,
        "N_independent_synthetic_panels": N_PANELS,
        "intervals": "finite_reference_ratio_envelope with alpha_reference=.01, alpha_score=.04, total_alpha=.05",
        "failures": "near-zero-overlap data are passed to production risk() with require_valid=true and retained as a failed planned case",
    }
    (out_dir / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    readme = f"""# Pion known-spectrum finite-reference score stress test

**Synthetic only.** `physical_score=null`; the Pion v1 evaluator and data remain unchanged. The signal model is
`C(t)=A0 f(m0,t)+A1 f(m1,t)`, with `f(m,t)=exp(-m t)+exp(-m(16-t))`. The reader's existing `statistics.risk()` is evaluated over a declared synthetic mass sensitivity domain `[0.30,0.60]` at six fixed points. It is not a continuous confidence set.

![Known-spectrum score ratios across reference masses](known_spectrum_reference_scores.png)

The four panels place the known true ground mass against the same reference grid and plot the paired score envelope `100×risk(local)/risk(candidate)`. A horizontal 100 line marks equal risk. The inside (`m0=.40`) and boundary (`m0=.30`) positive-excited cases show reference-dependent rank changes; the outside (`m0=.70`) case tests a truth beyond the declared family. The final panel uses a negative excited overlap chosen so the noiseless candidate correlator cancels at `t=2`. A separate near-zero ground-overlap control fails the existing amplitude-identifiability rule and stays in `failed`.

Each arm's risk comes from `tasks.pion_projection.statistics.risk` using 32 blocks and 32 paired resampling rows. The 128 panels are independent Gaussian perturbations generated with a fixed seed. Percentile/Bonferroni intervals are a pipeline stress display only: the panels have no Markov dependence, no coverage receipt, and no interpretation as calibrated confidence intervals. Denominators are 4 known-spectrum cases, 24 reference cells, 3,072 score-panel replicas, plus one near-zero-overlap planned failure.

Text flow: `known spectrum -> paired block panels -> production risk() at each mass point -> finite-family score envelope -> compare against 100; low-overlap fit failure remains failed`. This does not reconstruct PP/A4P from source bytes, handle a continuous `F0` enclosure, or complete dependent-block calibration. No production, validation, or sealed data were read.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(json.dumps(source_hashes, indent=2, sort_keys=True) + "\n")
    artifact_names = (
        "README.md", "known_spectrum_reference_scores.png", "protocol.json",
        "summary.json", "source_hashes.json",
    )
    artifact_hashes = {name: _sha256(out_dir / name) for name in artifact_names}
    (out_dir / "artifact_hashes.json").write_text(
        json.dumps({"artifacts": artifact_hashes}, indent=2, sort_keys=True) + "\n"
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(run(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
