"""Regression for the separate bounded-risk Markov method study."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

from tasks.pion_projection.robust_score_markov import (
    exact_family_coverage,
    exact_coverage,
    holdout_family_coverage,
    holdout_coverage,
    markov_mean_interval_over_rho_family,
    markov_mean_interval,
    markov_positive_count_distribution,
    simulate_stationary_panels,
)
from tasks.pion_projection.robust_score_markov_diagnostic import run
from tasks.pion_projection.robust_score_markov_family_diagnostic import (
    run as run_family_diagnostic,
)


def test_rho_zero_distribution_is_binomial_and_probability_normalized():
    n, theta, rho = 12, 0.25, 0.0
    p = (1.0 + theta) / 2.0
    actual = markov_positive_count_distribution(n, theta, rho)
    expected = np.asarray([
        math.comb(n, k) * p**k * (1.0 - p) ** (n - k)
        for k in range(n + 1)
    ])
    np.testing.assert_allclose(actual, expected, rtol=2e-13, atol=2e-15)
    assert abs(float(actual.sum()) - 1.0) < 1e-14


@pytest.mark.parametrize("rho", [0.0, 0.5, 0.9])
@pytest.mark.parametrize("theta", [-0.35, 0.0, 0.25])
def test_matched_markov_interval_has_nominal_or_higher_exact_coverage(rho, theta):
    result = exact_coverage(40, theta, rho, rho, alpha=0.05)
    assert result["coverage"] >= 0.95 - 2e-10
    assert result["probability_mass"] == pytest.approx(1.0, abs=2e-12)


def test_iid_assumption_under_covers_a_high_persistence_markov_chain():
    matched = exact_coverage(64, 0.0, 0.9, 0.9, alpha=0.04)
    misspecified = exact_coverage(64, 0.0, 0.9, 0.0, alpha=0.04)
    assert matched["coverage"] >= 0.96 - 2e-10
    assert misspecified["coverage"] < 0.60


@pytest.mark.parametrize("rho", [0.0, 0.5, 0.9])
@pytest.mark.parametrize("theta", [-0.2, 0.0, 0.15])
def test_finite_rho_family_hull_covers_every_member_law(rho, theta):
    alpha = 0.04 / 3
    family = (0.0, 0.5, 0.9)
    result = exact_family_coverage(40, theta, rho, family, alpha=alpha)
    assert result["rho_true_in_declared_family"] is True
    assert result["guaranteed_lower_bound"] == pytest.approx(1.0 - alpha)
    assert result["coverage"] >= 1.0 - alpha - 2e-10


def test_finite_rho_family_hull_is_wider_than_member_intervals_and_marks_off_grid():
    alpha = 0.04
    family = (0.0, 0.5, 0.9)
    for count in (0, 8, 16, 24, 32):
        lower, upper = markov_mean_interval_over_rho_family(
            count, 32, family, alpha=alpha,
        )
        for rho in family:
            member = markov_mean_interval(count, 32, rho, alpha=alpha)
            assert lower <= member[0] + 1e-12
            assert upper >= member[1] - 1e-12
    off_grid = exact_family_coverage(64, 0.0, 0.7, family, alpha=alpha)
    assert off_grid["rho_true_in_declared_family"] is False
    assert off_grid["guaranteed_lower_bound"] is None


def test_family_holdout_validates_state_alphabet():
    with pytest.raises(ValueError, match="contain only"):
        holdout_family_coverage(
            panels=np.asarray([[0, 1, -1]], dtype=np.int8), theta=0.0,
            rho_family=(0.0, 0.9), alpha=0.05,
        )


def test_interval_and_holdout_inputs_fail_closed():
    with pytest.raises(ValueError, match="rho"):
        markov_mean_interval(3, 8, 1.0, alpha=0.05)
    with pytest.raises(ValueError, match="contain only"):
        holdout_coverage(
            panels=np.asarray([[0, 1, -1]], dtype=np.int8), theta=0.0,
            rho_assumed=0.0, alpha=0.05,
        )
    with pytest.raises(ValueError, match="integer"):
        simulate_stationary_panels(n=8, theta=0.0, rho=0.0,
                                   replicates=0, seed=5)


def test_report_has_independent_holdout_and_hashes(tmp_path):
    output = tmp_path / "markov-method"
    summary = run(output, n_blocks=32, replicates=1000, seed=101)
    assert summary["classification"] == "SYNTHETIC_KNOWN_MARKOV_LAW_METHOD_STUDY"
    assert summary["physical_score"] is None
    assert summary["denominators"]["independent_holdout_panels"] == {
        "planned": 3000, "valid": 3000, "failed": 0, "abstained": 0,
    }
    assert summary["familywise"]["bonferroni_coverage_lower_bound_under_matched_law"] == pytest.approx(0.96)
    assert (output / "markov_bounded_risk_coverage.png").is_file()
    artifacts = json.loads((output / "artifact_hashes.json").read_text())[
        "artifacts"
    ]
    for name, expected in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    sources = json.loads((output / "source_hashes.json").read_text())
    for name, expected in sources.items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected


def test_finite_rho_family_report_records_off_grid_non_guarantee_and_hashes(tmp_path):
    output = tmp_path / "markov-family"
    summary = run_family_diagnostic(
        output, n_blocks=24, replicates=1000, seed=1234,
    )
    assert summary["physical_score"] is None
    assert summary["rho_family"] == [0.0, 0.5, 0.9]
    assert summary["denominators"]["independent_holdout_panels"] == {
        "planned": 3000, "valid": 3000, "failed": 0, "abstained": 0,
    }
    assert summary["off_family_sensitivity"]["rho_true_in_family"] is False
    assert summary["off_family_sensitivity"]["guaranteed_lower_bound"] is None
    assert (output / "finite_rho_family_coverage.png").is_file()
    artifacts = json.loads((output / "artifact_hashes.json").read_text())["artifacts"]
    for name, expected in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    sources = json.loads((output / "protocol.json").read_text())["source_hashes"]
    for name, expected in sources.items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected
