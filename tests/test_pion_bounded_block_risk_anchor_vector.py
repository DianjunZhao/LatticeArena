import numpy as np
import pytest
import hashlib
import json
from decimal import Decimal, localcontext
from fractions import Fraction

from tasks.pion_projection.bounded_block_risk_anchor_vector import (
    markov_anchor_mean_box,
)
from tasks.pion_projection.bounded_block_risk_anchor_vector_diagnostic import build_report
from tasks.pion_projection.bounded_block_risk_markov_gap import markov_gap_radius


def test_vector_box_uses_one_joint_tv_budget_and_componentwise_family_bound():
    samples = np.array([
        [0.2, -0.5, 0.8],
        [0.4, 0.1, 0.7],
        [0.3, 0.2, 0.9],
        [0.6, -0.2, 0.6],
    ])
    support = np.array([[0.0, 1.0], [-1.0, 1.0], [0.0, 1.0]])

    result = markov_anchor_mean_box(
        samples,
        support_bounds=support,
        gamma_ps_lower=0.4,
        alpha_anchor=0.05,
        initial_law_tv_bound=0.01,
        burn_in_units=8,
        stationary_start=False,
    )

    assert result["status"] == "CONDITIONAL_MARKOV_VECTOR_MEAN_BOX_ONLY"
    assert result["stationary_alpha_after_tv"] == pytest.approx(0.04)
    assert result["joint_coverage_probability_lower_bound"] == pytest.approx(0.95)
    exact_alpha_after_tv = (
        Fraction.from_float(0.05) - Fraction.from_float(0.01)
    )
    assert Fraction.from_float(result["stationary_alpha_after_tv"]) <= exact_alpha_after_tv
    alpha_interval = result["stationary_alpha_after_tv_interval_outward"]
    assert Fraction.from_float(alpha_interval[0]) <= exact_alpha_after_tv
    assert Fraction.from_float(alpha_interval[1]) >= exact_alpha_after_tv
    assert Fraction.from_float(result["joint_coverage_probability_lower_bound"]) <= (
        Fraction(1) - Fraction.from_float(0.05)
    )
    assert result["fit_target_interval"] is None
    assert result["common_bias_bound_C"] is None
    assert result["denominators"]["vector_box"] == {
        "planned": 1, "valid": 1, "failed": 0, "abstained": 0,
    }
    assert result["denominators"]["feature_coordinates"] == {
        "planned": 3, "valid": 3, "failed": 0, "abstained": 0,
    }
    assert result["denominators"]["anchor_state_rows"] == {
        "planned": 4, "valid": 4, "failed": 0, "abstained": 0,
    }

    for j, item in enumerate(result["feature_intervals"]):
        expected_radius = markov_gap_radius(
            blocks=len(samples),
            gamma_ps_lower=0.4,
            family=samples.shape[1],
            alpha_s=0.04,
            variance_bound=(support[j, 1] - support[j, 0]) ** 2 / 4.0,
            centered_abs_bound=support[j, 1] - support[j, 0],
        )
        assert item["raw_bernstein_radius"] == pytest.approx(expected_radius)
        lower, upper = item["confidence_interval"]
        assert support[j, 0] <= lower <= upper <= support[j, 1]


def test_vector_box_retains_coordinates_and_intervals_cover_the_sample_means():
    samples = np.array([
        [0.2, -0.5],
        [0.4, 0.1],
        [0.3, 0.2],
        [0.6, -0.2],
    ])
    result = markov_anchor_mean_box(
        samples,
        support_bounds=[(0.0, 1.0), (-1.0, 1.0)],
        gamma_ps_lower=0.5,
        alpha_anchor=0.05,
    )
    for j, item in enumerate(result["feature_intervals"]):
        lower, upper = item["confidence_interval"]
        exact_mean = sum(
            (Fraction.from_float(float(value)) for value in samples[:, j]),
            Fraction(0),
        ) / len(samples)
        assert Fraction.from_float(lower) <= exact_mean <= Fraction.from_float(upper)
        mean_lower, mean_upper = item["sample_mean_interval_outward"]
        assert Fraction.from_float(mean_lower) <= exact_mean <= Fraction.from_float(mean_upper)
        assert item["feature_index"] == j


def test_vector_box_radius_encloses_independent_high_precision_formula():
    samples = np.array([[0.13, -0.4], [0.52, 0.7], [0.31, 0.2]])
    alpha = 0.05
    tv = 0.003
    gamma = 0.37
    result = markov_anchor_mean_box(
        samples,
        support_bounds=[(0.0, 1.0), (-1.0, 1.0)],
        gamma_ps_lower=gamma,
        alpha_anchor=alpha,
        initial_law_tv_bound=tv,
        burn_in_units=4,
        stationary_start=False,
    )

    def decimal_fraction(value: Fraction) -> Decimal:
        return Decimal(value.numerator) / Decimal(value.denominator)

    exact_alpha = Fraction.from_float(alpha) - Fraction.from_float(tv)
    exact_gamma = Fraction.from_float(gamma)
    with localcontext() as ctx:
        ctx.prec = 240
        alpha_d = decimal_fraction(exact_alpha)
        gamma_d = decimal_fraction(exact_gamma)
        expected_radii = []
        for lower, upper in ((0.0, 1.0), (-1.0, 1.0)):
            width = decimal_fraction(
                Fraction.from_float(upper) - Fraction.from_float(lower)
            )
            log_tail = (Decimal(2 * samples.shape[1]) / alpha_d).ln()
            linear = Decimal(20) * width * log_tail
            variance = (
                Decimal(8) * log_tail
                * (Decimal(len(samples)) + Decimal(1) / gamma_d)
                * width * width / Decimal(4)
            )
            expected_radii.append(
                (linear + (linear * linear + Decimal(4) * gamma_d * variance).sqrt())
                / (Decimal(2) * gamma_d * Decimal(len(samples)))
            )

    for item, expected in zip(result["feature_intervals"], expected_radii):
        lower, upper = item["raw_bernstein_radius_interval_outward"]
        assert Decimal.from_float(lower) <= expected <= Decimal.from_float(upper)
        assert item["raw_bernstein_radius"] == upper


def test_vector_box_handles_subnormal_support_and_nearly_spent_tv_outward():
    smallest = float(np.nextafter(0.0, 1.0))
    subnormal = markov_anchor_mean_box(
        np.array([[0.0], [smallest]]),
        support_bounds=[(0.0, smallest)],
        gamma_ps_lower=1.0,
        alpha_anchor=0.05,
    )
    mean = Fraction.from_float(smallest) / 2
    mean_interval = subnormal["feature_intervals"][0]["sample_mean_interval_outward"]
    assert Fraction.from_float(mean_interval[0]) <= mean <= Fraction.from_float(mean_interval[1])
    assert subnormal["feature_intervals"][0]["confidence_interval"] == [0.0, smallest]

    alpha = 0.05
    tv = float(np.nextafter(alpha, 0.0))
    near_tv = markov_anchor_mean_box(
        np.array([[0.25], [0.75]]),
        support_bounds=[(0.0, 1.0)],
        gamma_ps_lower=0.5,
        alpha_anchor=alpha,
        initial_law_tv_bound=tv,
        burn_in_units=3,
        stationary_start=False,
    )
    exact_remaining = Fraction.from_float(alpha) - Fraction.from_float(tv)
    remaining_interval = near_tv["stationary_alpha_after_tv_interval_outward"]
    assert Fraction.from_float(remaining_interval[0]) <= exact_remaining
    assert Fraction.from_float(remaining_interval[1]) >= exact_remaining
    assert np.isfinite(near_tv["feature_intervals"][0]["raw_bernstein_radius"])


def test_vector_box_fails_closed_when_outward_radius_overflows_binary64():
    smallest = float(np.nextafter(0.0, 1.0))
    with pytest.raises(ValueError, match="overflow"):
        markov_anchor_mean_box(
            np.array([[0.5]]),
            support_bounds=[(0.0, 1.0)],
            gamma_ps_lower=smallest,
            alpha_anchor=0.05,
        )


@pytest.mark.parametrize("samples,support,match", [
    (np.array([[0.2, 1.1]]), [(0.0, 1.0), (0.0, 1.0)], "outside"),
    (np.array([[0.2, np.nan]]), [(0.0, 1.0), (0.0, 1.0)], "finite"),
    (np.array([[0.2 + 0.1j]]), [(0.0, 1.0)], "real-valued"),
    (np.array([0.2, 0.4]), [(0.0, 1.0)], "shape"),
    (np.array([[0.2]]), [(1.0, 1.0)], "increasing"),
])
def test_vector_box_rejects_invalid_observations_or_support(samples, support, match):
    with pytest.raises(ValueError, match=match):
        markov_anchor_mean_box(
            samples,
            support_bounds=support,
            gamma_ps_lower=0.5,
            alpha_anchor=0.05,
        )


def test_vector_box_fails_closed_when_tv_spends_anchor_alpha():
    with pytest.raises(ValueError, match="initial_law_tv_bound"):
        markov_anchor_mean_box(
            np.array([[0.2], [0.3]]),
            support_bounds=[(0.0, 1.0)],
            gamma_ps_lower=0.5,
            alpha_anchor=0.01,
            initial_law_tv_bound=0.01,
            burn_in_units=8,
            stationary_start=False,
        )


def test_vector_box_rejects_unrepresentable_numeric_parameters():
    with pytest.raises(ValueError, match="gamma_ps_lower"):
        markov_anchor_mean_box(
            np.array([[0.2], [0.3]]),
            support_bounds=[(0.0, 1.0)],
            gamma_ps_lower=10**10000,
            alpha_anchor=0.05,
        )


def test_vector_box_requires_consistent_startup_convention():
    with pytest.raises(ValueError, match="stationary start"):
        markov_anchor_mean_box(
            np.array([[0.2], [0.3]]),
            support_bounds=[(0.0, 1.0)],
            gamma_ps_lower=0.5,
            alpha_anchor=0.05,
            initial_law_tv_bound=0.001,
            stationary_start=True,
        )


def test_vector_box_report_has_hashed_text_flow_and_keeps_fit_target_open(tmp_path):
    output = tmp_path / "anchor-vector"
    report = build_report(output)
    manifest = json.loads((output / "artifact_hashes.json").read_text())
    receipt = json.loads((output / "run_receipt.json").read_text())

    assert report["status"] == "CONDITIONAL_VECTOR_MEAN_BOX_ONLY"
    assert report["physical_score"] is None
    assert report["target_fit_interval"] is None
    assert report["common_bias_bound_C"] is None
    readme = (output / "README.md").read_text()
    assert "Text flow:" in readme
    assert "not configurations, a Markov path" in readme
    assert "exact dyadic rational" in readme
    assert "complete binary64 row matrix -> exact dyadic Fraction" in readme
    assert "invalid or out-of-support row rejects the entire call" in readme
    assert receipt["status"] == "complete"
    assert receipt["denominators"]["vector_box"]["planned"] == 1
    assert receipt["denominators"]["anchor_state_rows"]["planned"] == 4000
    assert "directed Decimal log/Bernstein/sqrt interval" in receipt["text_flow"]
    assert "bounded_block_risk_anchor_vector.py" in receipt["scenario"]["source_hashes"]
    for name, expected in receipt["artifact_hashes"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    assert set(manifest) == {
        "README.md", "protocol.json", "result.json", "run_receipt.json",
    }
    for name, expected in manifest.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
