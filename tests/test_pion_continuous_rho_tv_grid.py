import hashlib
import json
from pathlib import Path

import numpy as np

from tasks.pion_projection.continuous_rho_tv_grid_diagnostic import build
from tasks.pion_projection.robust_score_markov import (
    markov_mean_interval_over_continuous_rho_tv_grid,
    markov_positive_count_distribution,
)


def test_continuous_rho_grid_correction_covers_off_grid_known_law():
    n, theta, rho_true, alpha = 8, 0.2, 0.37, 0.10
    intervals = [
        markov_mean_interval_over_continuous_rho_tv_grid(
            k, n, 0.0, 0.9, alpha=alpha, target_tv_fraction=0.5,
            theta_abs_bound=1.0, max_rho_knots=512,
        )
        for k in range(n + 1)
    ]
    assert {row["status"] for row in intervals} == {
        "CONDITIONAL_CONTINUOUS_RHO_TV_GRID"
    }
    assert len({row["rho_knot_count"] for row in intervals}) == 1
    assert all(row["alpha_grid"] > 0 for row in intervals)
    assert all(row["theoretical_coverage_lower_bound"] == 1.0 - alpha
               for row in intervals)
    truth = markov_positive_count_distribution(n, theta, rho_true)
    empirical_exact = sum(
        truth[k]
        for k, row in enumerate(intervals)
        if row["interval"][0] - 1e-10 <= theta <= row["interval"][1] + 1e-10
    )
    assert empirical_exact >= 1.0 - alpha - 1e-10


def test_continuous_rho_grid_abstains_on_knot_budget_or_tv_exhaustion():
    budget = markov_mean_interval_over_continuous_rho_tv_grid(
        2, 64, 0.0, 0.9, alpha=0.04 / 3, max_rho_knots=512,
    )
    assert budget["status"] == "ABSTAIN_GRID_BUDGET"
    assert budget["interval"] == [-1.0, 1.0]
    assert budget["required_rho_knots"] > budget["max_rho_knots"]

def test_continuous_rho_diagnostic_writes_coverage_width_and_source_receipts(tmp_path):
    output = tmp_path / "continuous-rho"
    summary = build(output)
    assert summary["physical_score"] is None
    fixture = summary["synthetic_fixture"]
    assert fixture["exact_law_coverage_at_off_grid_rho"] >= 0.9
    assert fixture["weighted_median_grid_hull_width"] >= fixture[
        "weighted_median_known_rho_width"
    ]
    assert any(row["reader_status"] == "ABSTAIN_GRID_BUDGET"
               for row in summary["n64_resource_screen"])
    assert (output / "continuous_rho_tv_tradeoff.png").is_file()
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, digest in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    root = Path(__file__).resolve().parents[1]
    for name, digest in summary["source_hashes"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
