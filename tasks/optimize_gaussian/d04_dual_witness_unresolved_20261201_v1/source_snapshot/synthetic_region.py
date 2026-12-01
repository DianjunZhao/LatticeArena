"""Synthetic finite-sample and mass-profile diagnostic for D04 Hotelling-F."""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import f as f_distribution

from tasks.optimize_gaussian import d04_raw_reference as reader
from tasks.optimize_gaussian.d04_matrix_normal_hotelling import (
    hotelling_candidate_decision_interval,
    hotelling_cutoff_interval,
    hotelling_statistic_interval,
    fit_known_row_covariance,
    profile_candidate_grid,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "d04_hotelling_known_r_20261201_v7"
N_REPLICATES = 2500
N_ROWS = 24
N_FEATURES = 3
ALPHA = 0.05
RHO = 0.65
BASE_SEED = 20261130117
PROFILE_SEED = 20261130118
_SOURCES = {
    "diagnostic": Path(__file__),
    "hotelling_helper": TASK_DIR / "d04_matrix_normal_hotelling.py",
    "d04_model": TASK_DIR / "d04_raw_reference.py",
    "tests": ROOT / "tests/test_optimize_d04_hotelling.py",
    "requirements": ROOT / "requirements.txt",
}


def _sha(payload: bytes) -> str:
    return sha256(payload).hexdigest()


def _json(path: Path, data: object) -> None:
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"refusing to write empty table: {path.name}")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _ar1_precision(rho: np.ndarray | float, n: int) -> np.ndarray:
    """Exact inverse of the unit-variance stationary AR(1) correlation."""
    rho_values = np.atleast_1d(np.asarray(rho, dtype=float))
    if np.any(~np.isfinite(rho_values)) or np.any(np.abs(rho_values) >= 1.0):
        raise ValueError("AR(1) rho must be finite with absolute value below one")
    output = np.zeros((len(rho_values), n, n), dtype=float)
    denominator = 1.0 - rho_values**2
    diagonal = np.ones((len(rho_values), n), dtype=float)
    if n > 2:
        diagonal[:, 1:-1] += rho_values[:, None] ** 2
    output[:, np.arange(n), np.arange(n)] = diagonal / denominator[:, None]
    off = -rho_values / denominator
    idx = np.arange(n - 1)
    output[:, idx, idx + 1] = off[:, None]
    output[:, idx + 1, idx] = off[:, None]
    return output


def _wilson_interval(successes: int, trials: int) -> tuple[float, float]:
    z = 1.959963984540054
    p = successes / trials
    scale = 1.0 + z * z / trials
    center = (p + z * z / (2.0 * trials)) / scale
    half = z * np.sqrt(p * (1.0 - p) / trials + z * z / (4.0 * trials**2)) / scale
    return float(center - half), float(center + half)


def _draw_matrix_normal(rng: np.random.Generator, count: int, n: int,
                        mean: np.ndarray, row_rho: float,
                        feature_covariance: np.ndarray, *,
                        heavy_tail_df: float | None = None) -> np.ndarray:
    row_cov = row_rho ** np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    row_chol = np.linalg.cholesky(row_cov)
    feature_chol = np.linalg.cholesky(feature_covariance)
    if heavy_tail_df is not None:
        degrees = float(heavy_tail_df)
        if not np.isfinite(degrees) or degrees <= 2.0:
            raise ValueError("heavy-tail control requires finite df > 2")
        z = rng.standard_t(degrees, size=(count, n, len(mean)))
        z *= np.sqrt((degrees - 2.0) / degrees)  # unit marginal variance
    else:
        z = rng.normal(size=(count, n, len(mean)))
    correlated_rows = np.einsum("ij,bjd->bid", row_chol, z, optimize=True)
    correlated = correlated_rows @ feature_chol.T
    return correlated + mean[None, None, :]


def _coverage_for_precision(x: np.ndarray, precision: np.ndarray,
                            truth: np.ndarray) -> np.ndarray:
    count, n, d = x.shape
    ones = np.ones(n, dtype=float)
    if precision.ndim == 2:
        precision_one = precision @ ones
        information = float(ones @ precision_one)
        mean = np.einsum("i,bid->bd", precision_one, x, optimize=True) / information
    else:
        precision_one = np.einsum("bij,j->bi", precision, ones, optimize=True)
        information = np.einsum("i,bi->b", ones, precision_one, optimize=True)
        mean = np.einsum("bi,bid->bd", precision_one, x, optimize=True) / information[:, None]
    residual = x - mean[:, None, :]
    if precision.ndim == 2:
        precision_residual = np.einsum("ij,bjd->bid", precision, residual, optimize=True)
    else:
        precision_residual = np.einsum("bij,bjd->bid", precision, residual, optimize=True)
    scatter = np.einsum("bni,bnj->bij", residual, precision_residual,
                        optimize=True) / (n - 1)
    scatter = 0.5 * (scatter + np.swapaxes(scatter, 1, 2))
    delta = mean - truth[None, :]
    solved = np.linalg.solve(scatter, delta[..., None])[..., 0]
    q = information * np.einsum("bi,bi->b", delta, solved, optimize=True)
    cutoff = d * (n - 1) / (n - d) * f_distribution.isf(ALPHA, d, n - d)
    return q <= cutoff


def _estimate_rho(x: np.ndarray) -> np.ndarray:
    centered = x - np.mean(x, axis=1, keepdims=True)
    denominator = np.sum(centered[:, :-1, :] ** 2, axis=(1, 2))
    numerator = np.sum(centered[:, 1:, :] * centered[:, :-1, :], axis=(1, 2))
    if np.any(~np.isfinite(denominator)) or np.any(denominator <= 0.0):
        raise ValueError("cannot estimate rho from a constant or non-finite panel")
    return np.clip(numerator / denominator, -0.95, 0.95)


def _coverage_diagnostic() -> tuple[list[dict[str, object]], dict[str, np.ndarray]]:
    rng = np.random.default_rng(BASE_SEED)
    truth = np.array([0.25, -0.4, 0.8])
    scales = np.array([0.7, 1.0, 1.25])
    feature_corr = 0.35 ** np.abs(np.subtract.outer(np.arange(N_FEATURES),
                                                     np.arange(N_FEATURES)))
    sigma = scales[:, None] * feature_corr * scales[None, :]
    iid = np.eye(N_ROWS)
    scenarios = [
        ("R=I; correct known", 0.0, _ar1_precision(0.0, N_ROWS)[0], None),
        ("AR(1); correct known R", RHO, _ar1_precision(RHO, N_ROWS)[0], None),
        ("AR(1); wrong R=I", RHO, np.linalg.inv(iid), None),
        ("AR(1); same-panel rho plug-in", RHO, None, None),
        ("AR(1); elementwise t5 control", RHO, _ar1_precision(RHO, N_ROWS)[0], 5.0),
        ("AR(1); elementwise t3 stress", RHO, _ar1_precision(RHO, N_ROWS)[0], 3.0),
    ]
    rows: list[dict[str, object]] = []
    coverages: dict[str, np.ndarray] = {}
    for label, true_rho, assumed_precision, heavy_tail_df in scenarios:
        x = _draw_matrix_normal(rng, N_REPLICATES, N_ROWS, truth, true_rho,
                                sigma, heavy_tail_df=heavy_tail_df)
        if label.startswith("AR(1); same-panel"):
            rho_hat = _estimate_rho(x)
            precision = _ar1_precision(rho_hat, N_ROWS)
        else:
            precision = assumed_precision
        covered = _coverage_for_precision(x, precision, truth)
        successes = int(np.count_nonzero(covered))
        low, high = _wilson_interval(successes, N_REPLICATES)
        rows.append({
            "scenario": label,
            "planned_replicates": N_REPLICATES,
            "valid_replicates": N_REPLICATES,
            "failed_replicates": 0,
            "abstained_replicates": 0,
            "covered": successes,
            "coverage": successes / N_REPLICATES,
            "wilson95_low": low,
            "wilson95_high": high,
            "nominal": 1.0 - ALPHA,
            "true_row_rho": true_rho,
            "analysis_R": ("same-panel fitted AR1" if assumed_precision is None
                           else ("known AR1" if (label.startswith("AR(1); correct")
                                                   or heavy_tail_df is not None) else "I")),
            "feature_dimension": N_FEATURES,
            "row_count": N_ROWS,
        })
        coverages[label] = covered
    return rows, coverages


def _profile_mass_diagnostic() -> tuple[dict[str, object], list[dict[str, object]], np.ndarray]:
    rng = np.random.default_rng(PROFILE_SEED)
    truth_masses = np.array([0.31, 0.95])
    design, labels = reader._design(truth_masses, nstates=2, tmin=2)
    amplitudes = np.array([0.80, 0.08, 1.00, 0.12, 0.60, 0.05, 0.40, -0.03])
    mean = design @ amplitudes
    if len(mean) != 27 or len(labels) != 27:
        raise ValueError("D04 two-state model feature order changed unexpectedly")

    d = len(mean)
    row_count = 64
    rho = 0.4
    row_covariance = rho ** np.abs(np.subtract.outer(np.arange(row_count),
                                                      np.arange(row_count)))
    feature_scales = np.maximum(0.08 * np.abs(mean), 0.0025)
    feature_corr = 0.30 ** np.abs(np.subtract.outer(np.arange(d), np.arange(d)))
    feature_covariance = feature_scales[:, None] * feature_corr * feature_scales[None, :]
    sample = _draw_matrix_normal(rng, 1, row_count, mean, rho, feature_covariance)[0]
    region = fit_known_row_covariance(sample, row_covariance, alpha=ALPHA)
    cutoff_certificate = hotelling_cutoff_interval(region, precision_dps=80)

    mass_grid = np.linspace(0.001, 0.80, 161)
    nuisance_count = 55
    candidate_means = np.empty((len(mass_grid), nuisance_count, d), dtype=float)
    lower_factor = np.linalg.cholesky(region.feature_scatter)
    whitened_center = np.linalg.solve(lower_factor, region.mean)
    for mass_index, ground_mass in enumerate(mass_grid):
        excited_grid = np.linspace(ground_mass + 0.08, 1.8, nuisance_count)
        for excited_index, excited_mass in enumerate(excited_grid):
            model_design, model_labels = reader._design(
                np.array([ground_mass, excited_mass]), nstates=2, tmin=2,
            )
            if model_labels != labels:
                raise ValueError("D04 profile design changed feature ordering")
            whitened_design = np.linalg.solve(lower_factor, model_design)
            profiled_amplitudes, *_ = np.linalg.lstsq(
                whitened_design, whitened_center, rcond=None,
            )
            candidate_means[mass_index, excited_index] = model_design @ profiled_amplitudes

    # A single feasible boundary witness is sufficient to prove that this
    # synthetic ellipsoid has no strictly positive lower-mass projection.
    zero_excited_grid = np.linspace(0.08, 1.8, nuisance_count)
    zero_candidates = np.empty((1, nuisance_count, d), dtype=float)
    zero_amplitudes = np.empty((nuisance_count, amplitudes.size), dtype=float)
    for excited_index, excited_mass in enumerate(zero_excited_grid):
        model_design, model_labels = reader._design(
            np.array([0.0, excited_mass]), nstates=2, tmin=2,
        )
        if model_labels != labels:
            raise ValueError("D04 zero-mass witness changed feature ordering")
        whitened_design = np.linalg.solve(lower_factor, model_design)
        profiled_amplitudes, *_ = np.linalg.lstsq(
            whitened_design, whitened_center, rcond=None,
        )
        zero_amplitudes[excited_index] = profiled_amplitudes
        zero_candidates[0, excited_index] = model_design @ profiled_amplitudes
    zero_profile = profile_candidate_grid(region, [0.0], zero_candidates)
    zero_mass_q = float(zero_profile["profile_quadratic"][0])
    witness_index = int(np.argmin([
        region.statistic(candidate) for candidate in zero_candidates[0]
    ]))
    witness_mean = zero_candidates[0, witness_index]
    witness_q = region.statistic(witness_mean)
    witness_inside = bool(witness_q <= region.quadratic_cutoff)
    if not np.isclose(witness_q, zero_mass_q, rtol=1e-12, atol=1e-10):
        raise ArithmeticError("explicit zero-mass witness does not reproduce profiled Q")
    interval_mean = _zero_mass_model_mean_interval(
        float(zero_excited_grid[witness_index]), zero_amplitudes[witness_index],
    )
    interval_q = hotelling_statistic_interval(
        region, interval_mean, precision_dps=80,
    )
    if not interval_q["inside_stored_cutoff"]:
        raise ArithmeticError("interval arithmetic did not prove the zero-mass candidate below the stored cutoff")
    exact_cutoff_decision = hotelling_candidate_decision_interval(
        region, interval_mean, precision_dps=80,
    )
    if exact_cutoff_decision["decision"] != "CERTIFIED_COMPATIBLE_WITH_EXACT_CUTOFF":
        raise ArithmeticError("interval arithmetic did not prove the candidate below the exact Hotelling cutoff")
    interval_q["exact_cutoff_decision"] = exact_cutoff_decision["decision"]
    interval_q["exact_cutoff_certificate"] = exact_cutoff_decision["cutoff"]
    interval_q["exact_cutoff_minus_q_interval"] = (
        exact_cutoff_decision["exact_cutoff_minus_quadratic_interval"]
    )
    interval_q["exact_cutoff_minus_q_lower"] = (
        exact_cutoff_decision["exact_cutoff_minus_quadratic_lower"]
    )

    profile = profile_candidate_grid(region, mass_grid, candidate_means)
    interval = profile["grid_interval"]
    summary = {
        "feature_count": d,
        "row_count": row_count,
        "known_row_covariance": f"stationary AR(1), rho={rho}",
        "feature_order": [[name, int(t)] for name, t in labels],
        "true_ordered_masses": truth_masses.tolist(),
        "alpha": ALPHA,
        "quadratic_cutoff": region.quadratic_cutoff,
        "exact_hotelling_cutoff": cutoff_certificate,
        "mass_grid_count": int(len(mass_grid)),
        "excited_mass_grid_count_per_ground_mass": nuisance_count,
        "accepted_ground_mass_grid_count": int(np.count_nonzero(profile["accepted"])),
        "discrete_accepted_ground_mass_hull": interval.tolist(),
        "lower_mass_grid_endpoint_accepted": bool(profile["accepted"][0]),
        "upper_mass_grid_endpoint_accepted": bool(profile["accepted"][-1]),
        "zero_mass_feasible_grid_witness_q": zero_mass_q,
        "zero_mass_feasible_grid_witness_inside_ellipsoid": bool(
            zero_mass_q <= region.quadratic_cutoff
        ),
        "zero_mass_feasible_witness": {
            "ground_mass": 0.0,
            "excited_mass": float(zero_excited_grid[witness_index]),
            "linear_amplitudes": zero_amplitudes[witness_index].tolist(),
            "quadratic_form": witness_q,
            "quadratic_cutoff": float(region.quadratic_cutoff),
            "inside_ellipsoid": witness_inside,
            "replay": "fixed candidate mean evaluated by HotellingRegion.statistic; no local mass optimizer is used for this witness",
            "arithmetic_scope": "80-dps interval enclosures of the exact exponential model mean, Hotelling Q, and mathematical F cutoff; matrix-normal assumptions are not certified",
            "interval_q_certificate": interval_q,
        },
        "lower_mass_projection_from_witness": (
            "zero for this toy's m0>=0 domain relative to the exact Hotelling cutoff: an interval-enclosed m0=0 candidate lies inside"
            if interval_q["inside_stored_cutoff"] else "not established"
        ),
        "positive_lower_mass_bound_identified_by_grid": bool(
            np.any(profile["accepted"]) and not profile["accepted"][0]
        ),
        "profile_status": "FINITE_GRID_HULL_ONLY_NOT_A_CONTINUOUS_GLOBAL_CERTIFICATE",
        "amplitude_profile": "unconstrained weighted least squares, matching the current reader convention",
    }
    rows = [{
        "ground_mass_grid": float(mass),
        "profile_quadratic_min_over_excited_mass_and_amplitudes": float(q),
        "accepted_on_grid": bool(accepted),
        "quadratic_cutoff": region.quadratic_cutoff,
        "true_ground_mass": float(truth_masses[0]),
    } for mass, q, accepted in zip(profile["mass_grid"], profile["profile_quadratic"],
                                    profile["accepted"])]
    return summary, rows, profile["profile_quadratic"]


def _zero_mass_model_mean_interval(
    excited_mass: float, amplitudes: np.ndarray, *, precision_dps: int = 80,
) -> list[object]:
    """Evaluate the D04 periodic two-state mean map with interval exponentials."""
    from mpmath.ctx_iv import MPIntervalContext

    interval_context = MPIntervalContext()
    interval_context.dps = precision_dps

    def exact_float(value: float):
        numeric = float(value)
        if not np.isfinite(numeric):
            raise ValueError("interval model parameters must be finite binary64 values")
        numerator, denominator = numeric.as_integer_ratio()
        return interval_context.mpf(numerator) / denominator

    if amplitudes.shape != (8,) or not np.isfinite(amplitudes).all():
        raise ValueError("two-state D04 interval model requires eight finite linear amplitudes")
    if (isinstance(precision_dps, bool) or not isinstance(precision_dps, int)
            or precision_dps < 30):
        raise ValueError("precision_dps must be an integer of at least 30")
    masses = (interval_context.mpf(0), exact_float(excited_mass))
    beta = [exact_float(value) for value in amplitudes]
    pp_basis = []
    for time in range(2, 9):
        pp_basis.append([
            interval_context.exp(-mass * time) + interval_context.exp(-mass * (16 - time))
            for mass in masses
        ])
    a4p_basis = []
    for time in range(2, 8):
        a4p_basis.append([
            interval_context.exp(-mass * time) - interval_context.exp(-mass * (16 - time))
            for mass in masses
        ])
    prediction = []
    for channel in range(3):
        for basis in pp_basis:
            prediction.append(sum(
                basis[state] * beta[channel * 2 + state]
                for state in range(2)
            ))
    for basis in a4p_basis:
        prediction.append(sum(
            basis[state] * beta[6 + state] for state in range(2)
        ))
    return prediction


def _plot(path: Path, coverage_rows: list[dict[str, object]], profile_rows: list[dict[str, object]],
          cutoff: float, zero_mass_q: float,
          interval_q: dict[str, object]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), constrained_layout=True)
    ax = axes[0]
    y = np.arange(len(coverage_rows))
    values = np.array([float(row["coverage"]) for row in coverage_rows])
    lower = np.array([float(row["wilson95_low"]) for row in coverage_rows])
    upper = np.array([float(row["wilson95_high"]) for row in coverage_rows])
    labels = [str(row["scenario"]) for row in coverage_rows]
    ax.errorbar(values, y, xerr=[values - lower, upper - values], fmt="o", capsize=3,
                color="#245b88")
    ax.axvline(1.0 - ALPHA, color="#b43c39", linestyle="--", label="nominal 95%")
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_xlim(0.75, 1.0)
    ax.set_xlabel("empirical ellipsoid coverage (Wilson 95% interval)")
    ax.set_title(f"Synthetic coverage; {N_REPLICATES} panels per row")
    ax.grid(axis="x", alpha=0.25)
    ax.legend(loc="lower right")

    ax = axes[1]
    masses = np.array([float(row["ground_mass_grid"]) for row in profile_rows])
    q = np.array([float(row["profile_quadratic_min_over_excited_mass_and_amplitudes"])
                  for row in profile_rows])
    accepted = np.array([bool(row["accepted_on_grid"]) for row in profile_rows])
    ax.plot(masses, q, color="#245b88", lw=1.7, label="profiled over excited mass + amplitudes")
    ax.axhline(cutoff, color="#b43c39", linestyle="--",
                label="interval-certified Hotelling-F cutoff")
    ax.axvline(0.31, color="#41835b", linestyle=":", label="synthetic truth")
    ax.scatter([0.0], [zero_mass_q], marker="*", s=100, color="#8d3d8f",
               label="m0=0 interval-enclosed witness")
    ax.annotate(
        f"Q upper={float(interval_q['quadratic_upper']):.8f}\n"
        f"exact cutoff={float(interval_q['exact_cutoff_certificate']['correctly_rounded_binary64']):.8f}\n"
        f"cutoff−Q lower={float(interval_q['exact_cutoff_minus_q_lower']):.5f}",
        xy=(0.0, zero_mass_q), xytext=(0.055, cutoff * 0.52),
        arrowprops={"arrowstyle": "->", "color": "#8d3d8f"}, fontsize=8,
    )
    if np.any(accepted):
        ax.axvspan(masses[accepted][0], masses[accepted][-1], color="#70b87a", alpha=0.18,
                   label="accepted grid hull")
    ax.set_xlabel("ground mass m0")
    ax.set_ylabel("minimum Hotelling quadratic form on finite grid")
    ax.set_title("D04-shaped two-state PP/A4P projection")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
    fig.suptitle("Known-R matrix-normal candidate: exact ellipsoid, synthetic assumptions")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def _source_hashes() -> dict[str, str]:
    return {name: _sha(path.read_bytes()) for name, path in _SOURCES.items()}


def build(output: str | Path = DEFAULT_OUT) -> Path:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite existing D04 report: {out}")
    out.mkdir(parents=True)
    protocol = {
        "schema": "d04-known-r-hotelling-synthetic-diagnostic-v4",
        "purpose": "conditional CPU method screen; no physical E-chain gate",
        "coverage": {
            "replicates_per_scenario": N_REPLICATES,
            "n_rows": N_ROWS,
            "feature_dimension": N_FEATURES,
            "alpha": ALPHA,
            "true_AR1_rho_for_dependent_scenarios": RHO,
            "seed": BASE_SEED,
            "feature_covariance": "diagonal scales [0.7,1.0,1.25] times Toeplitz correlation 0.35^|i-j|",
            "negative_controls": ["wrong R=I", "same-panel estimated rho plug-in",
                                  "elementwise t5 and t3 innovations"],
            "uncertainty": "Wilson 95% Monte Carlo interval for each empirical coverage",
        },
        "mass_profile": {
            "seed": PROFILE_SEED,
            "n_rows": 64,
            "feature_dimension": 27,
            "model": "current reader's periodic two-state PP-even plus A4P-odd design; t=2..8",
            "true_ordered_masses": [0.31, 0.95],
            "row_covariance": "known stationary AR(1), rho=0.4",
            "grid": "161 ground masses in [0.001,0.80]; 55 ordered excited masses per ground mass",
            "amplitude_profile": "unconstrained weighted least squares",
            "zero_mass_witness": "80-dps interval arithmetic encloses the D04 exponential model mean and Q, then compares them with an interval-enclosed mathematical F cutoff",
            "claim_boundary": "finite grid hull only; interval-enclosed m0=0 point resolves the lower projection relative to the exact cutoff, but not the continuous upper endpoint or full accepted-set certificate",
        },
        "interval_arithmetic": {
            "library": "mpmath.iv",
            "version": "1.4.1",
            "precision_dps": 80,
            "input_rule": "binary64 model parameters and stored region values interpreted as exact dyadic rationals",
            "scope": "Q arithmetic and mathematical cutoff rounding for odd feature/residual degrees of freedom; not a statistical-assumption certificate",
        },
        "hotelling_cutoff": "d*(n-1)/(n-d)*F_{d,n-d}(1-alpha); exact beta-CDF interval root for the 27/37 toy",
        "no_regularization": True,
        "sealed_or_production_data_opened": False,
    }
    _json(out / "protocol.json", protocol)
    coverage_rows, _ = _coverage_diagnostic()
    _csv(out / "coverage.csv", coverage_rows)
    profile_summary, profile_rows, _ = _profile_mass_diagnostic()
    _csv(out / "mass_profile_grid.csv", profile_rows)
    _json(out / "summary.json", {
        "coverage": coverage_rows,
        "mass_profile": profile_summary,
        "overall_status": "SYNTHETIC_CONDITIONAL_ONLY_D04_NOT_READY_UNCERTIFIED",
    })
    _plot(out / "hotelling_coverage_and_mass_profile.png", coverage_rows, profile_rows,
          float(profile_summary["quadratic_cutoff"]),
          float(profile_summary["zero_mass_feasible_grid_witness_q"]),
          profile_summary["zero_mass_feasible_witness"]["interval_q_certificate"])
    _json(out / "source_hashes.json", _source_hashes())
    readme = """# D04 known-R Hotelling CPU diagnostic\n\n""" \
        "This package checks a conditional matrix-normal/Hotelling-F candidate with deterministic synthetic inputs. " \
        "The left panel compares exact-assumption controls (known identity and known AR(1) row covariance) with " \
        "three assumption-failure controls. Bars show Wilson 95% Monte Carlo intervals and the horizontal axis " \
        "includes the nominal 95% line. The right panel profiles the current two-state periodic PP-even/A4P-odd " \
        "mean model over a finite ordered-mass grid and unconstrained amplitudes; the shaded hull is discrete and " \
        "is not a continuous global certificate. The package also records the explicit excited mass, unconstrained " \
        "linear amplitudes, and quadratic form of one m0=0 candidate. An 80-dps mpmath interval calculation " \
        "encloses the exact exponential-model mean and Hotelling quadratic form. For the odd degrees of freedom " \
        "(d, n-d)=(27,37), an exact-rational finite Fourier expansion of the regularized beta CDF and monotone " \
        "interval bisection enclose the mathematical F cutoff; the Q interval lies below that cutoff interval, " \
        "so this toy has no positive lower mass bound under the stated model. The interval does not certify " \
        "the statistical assumptions, the upper " \
        "endpoint, or the full accepted set, and is reported only as a numerical method diagnostic.\n\n" \
        "The exact claim requires a fixed known positive-definite row covariance R, matrix-normal rows, unknown " \
        "positive-definite feature covariance, n>d, fixed support, and unregularized full-rank scatter. Same-panel " \
        "rho fitting, wrong R, and t5/t3 innovations are negative controls. The simulation does not establish that " \
        "any physical E-chain meets these assumptions, does not produce a D04 reference pass, and does not open " \
        "sealed or production inputs. Reproduce from the repository root with `python -m " \
        "tasks.optimize_gaussian.d04_hotelling_known_r_diagnostic`.\n"
    (out / "README.md").write_text(readme, encoding="utf-8")
    artifact_hashes = {
        path.name: _sha(path.read_bytes()) for path in sorted(out.iterdir())
        if path.is_file() and path.name != "artifact_hashes.json"
    }
    _json(out / "artifact_hashes.json", artifact_hashes)
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(build(args.out))


if __name__ == "__main__":
    main()
