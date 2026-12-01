from __future__ import annotations

import hashlib
import json
from fractions import Fraction

import numpy as np
import pytest

from tasks.optimize_gaussian.chebyshev_baseline import (
    approximate_unitarity_spectral_parameters,
)
from tasks.optimize_gaussian.d11_spectral_fraction_certificate import (
    _sqrt_fraction_bounds,
    build_d11_fraction_certificate,
    certify_stored_link_residuals,
)
from tasks.optimize_gaussian.d11_link_residual_pipeline_diagnostic import (
    build as build_link_pipeline,
)
from tasks.optimize_gaussian.d11_spectral_fraction_diagnostic import build


ROOT = __import__("pathlib").Path(__file__).resolve().parents[1]


def _frac(text: str) -> Fraction:
    numerator, denominator = text.split("/", 1)
    return Fraction(int(numerator), int(denominator))


def _bernstein_value(controls: tuple[Fraction, ...], y: Fraction) -> Fraction:
    from math import comb

    return sum(
        controls[index] * comb(4, index) * y**index * (1 - y) ** (4 - index)
        for index in range(5)
    )


def _controls(epsilon: float) -> tuple[float, ...]:
    float_floor = approximate_unitarity_spectral_parameters(epsilon)["minimum_b0"]
    rational_floor = build_d11_fraction_certificate(
        epsilon, [1.0, 1.0, 1.0, 1.0, 1.0],
    )["minimum_b0_binary64_ceiling"]
    floor = max(float_floor, rational_floor)
    return (floor, max(floor, 0.25), max(floor, 0.5), max(floor, 0.75), 1.0)


def test_integer_sqrt_bracket_encloses_exact_dyadic_input_and_keeps_sub_ulp_delta():
    value = 1 + Fraction.from_float(1e-20)
    lower, upper = _sqrt_fraction_bounds(value, 192)
    assert lower * lower <= value <= upper * upper
    assert upper - lower <= Fraction(1, 1 << 192)
    assert lower > 1


def test_exact_link_gram_receipt_is_zero_for_identity_and_permutation_links():
    identity = np.eye(3, dtype=np.complex128)
    permutation = np.array(
        [[0, 1, 0], [-1, 0, 0], [0, 0, 1]], dtype=np.complex128,
    )
    result = certify_stored_link_residuals(np.stack((identity, permutation)))
    assert result["link_count"] == 2
    assert result["worst_link_index"] == 0
    assert result["epsilon_upper_fraction"] == "0/1"
    assert result["epsilon_binary64_upper"] == 0.0
    assert result["stored_value_residual_arithmetic_certified"] is True
    assert result["source_bytes_authenticated"] is False
    assert result["su3_determinant_certified"] is False


def test_complex_link_residual_uses_tighter_induced_bound_and_covers_exact_norm():
    shear = 1e-3
    link = np.eye(3, dtype=np.complex128)
    link[0, 1] = 1j * shear
    result = certify_stored_link_residuals(link)
    row = result["per_link"][0]
    selected = _frac(row["spectral_norm_upper_fraction"])
    frobenius = _frac(row["frobenius_norm_upper_fraction"])
    induced = _frac(row["induced_norm_upper_fraction"])
    a = Fraction.from_float(shear)
    discriminant = a**4 + 4 * a**2
    lambda_upper = (a**2 + _sqrt_fraction_bounds(discriminant, 192)[1]) / 2

    assert selected == induced
    assert selected <= frobenius
    assert selected >= lambda_upper
    assert result["epsilon_binary64_upper"] >= float(selected)
    assert result["link_count"] == 1


def test_diagonal_link_residual_receipt_covers_stored_binary64_scaling():
    scale = np.sqrt(1.001)
    link = np.diag([scale, 1.0, 1.0]).astype(np.complex128)
    result = certify_stored_link_residuals(link)
    exact_residual = Fraction.from_float(float(scale)) ** 2 - 1
    assert _frac(result["epsilon_upper_fraction"]) >= exact_residual
    assert result["epsilon_binary64_upper"] >= float(exact_residual)
    assert result["worst_link_index"] == 0


@pytest.mark.parametrize("links", [
    np.ones((2, 2)),
    np.ones((1, 3, 2)),
    np.ones((1, 3, 3), dtype=int),
    np.array([[["1", "0", "0"], ["0", "1", "0"], ["0", "0", "1"]]]),
    np.full((1, 3, 3), np.nan, dtype=np.float64),
])
def test_link_residual_receipt_rejects_malformed_or_nonfinite_arrays(links):
    with pytest.raises(ValueError):
        certify_stored_link_residuals(links)


@pytest.mark.parametrize("epsilon", [0.0, 1e-20, 1e-5, 1e-3, 1e-2, 1e-1])
def test_scalar_certificate_outwardly_contains_every_exact_fraction(epsilon):
    result = build_d11_fraction_certificate(epsilon, _controls(epsilon))
    d_lo, d_hi = map(_frac, result["d_fraction_interval"])
    y_lo, y_hi = map(_frac, result["y_fraction_interval"])
    h_lo, h_hi = map(_frac, result["h_fraction_interval"])
    p_lo, p_hi = map(_frac, result["bernstein_response_fraction_interval"])
    g_lo, g_hi = map(_frac, result["gaussian_step_fraction_interval"])
    sandwich = _frac(result["sandwich_operator_norm_fraction_upper"])
    assert d_lo <= d_hi
    assert y_lo == -d_hi and y_hi == 1 + d_hi
    assert h_lo == -12 * (1 + d_hi) and h_hi == 12 * d_hi
    assert p_lo >= 0
    assert sandwich >= max(abs(g_lo), abs(g_hi)) ** 4 * p_hi

    for fraction_values, float_values in (
        ((d_lo, d_hi), result["d_float_outward_interval"]),
        ((y_lo, y_hi), result["y_float_outward_interval"]),
        ((h_lo, h_hi), result["h_float_outward_interval"]),
        ((p_lo, p_hi), result["bernstein_response_float_outward_interval"]),
        ((g_lo, g_hi), result["gaussian_step_float_outward_interval"]),
    ):
        assert Fraction.from_float(float_values[0]) <= fraction_values[0]
        assert Fraction.from_float(float_values[1]) >= fraction_values[1]
    assert Fraction.from_float(
        result["sandwich_operator_norm_binary64_upper"]
    ) >= sandwich
    assert result["conditional_scalar_enclosure_certified"] is True
    assert result["epsilon_source_residual_certified"] is False
    assert result["operator_roundoff_certified"] is False
    assert result["physical_score"] is None


def test_degree4_response_is_nonnegative_and_below_certified_upper_on_expanded_grid():
    epsilon = 1e-3
    controls_float = _controls(epsilon)
    result = build_d11_fraction_certificate(epsilon, controls_float)
    controls = tuple(Fraction.from_float(value) for value in controls_float)
    d_hi = _frac(result["d_fraction_interval"][1])
    p_hi = _frac(result["bernstein_response_fraction_interval"][1])
    for numerator in range(101):
        y = -d_hi + Fraction(numerator, 100) * (1 + 2 * d_hi)
        response = _bernstein_value(controls, y)
        assert response >= 0
        assert response <= p_hi


def test_guard_rejects_controls_below_certified_floor_and_nonfinite_domain():
    with pytest.raises(ValueError, match="certified minimum_b0"):
        build_d11_fraction_certificate(1e-3, [0.0, 0.25, 0.5, 0.75, 1.0])
    with pytest.raises(ValueError, match="nonnegative"):
        build_d11_fraction_certificate(-1e-3, [0.0, 0.25, 0.5, 0.75, 1.0])
    with pytest.raises(ValueError, match="overflows"):
        build_d11_fraction_certificate(1e308, [1.0, 1.0, 1.0, 1.0, 1.0])


def test_report_records_theorem_scope_plot_and_hashes(tmp_path):
    output = tmp_path / "d11-fraction-report"
    summary = build(output)
    assert summary["status"] == "CONDITIONAL_SCALAR_GUARD_CERTIFIED"
    assert summary["cases"] == {"planned": 6, "valid": 6, "failed": 0, "abstained": 0}
    assert summary["physical_evidence"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }
    protocol = json.loads((output / "protocol.json").read_text())
    for source in protocol["source_hashes"].values():
        live = hashlib.sha256((ROOT / source["path"]).read_bytes()).hexdigest()
        snap = hashlib.sha256((output / source["snapshot"]).read_bytes()).hexdigest()
        assert live == snap == source["sha256"]
    for relative, expected in json.loads((output / "artifact_hashes.json").read_text()).items():
        actual = hashlib.sha256((output / relative).read_bytes()).hexdigest()
        assert actual == expected
    assert (output / "spectral_fraction_certificate.png").is_file()
    readme = (output / "README.md").read_text()
    assert "does **not** show that any production link satisfies epsilon" in readme
    assert len((output / "case_results.jsonl").read_text().splitlines()) == 6


def test_link_pipeline_report_binds_fixtures_and_keeps_production_abstained(tmp_path):
    output = tmp_path / "d11-link-pipeline"
    summary = build_link_pipeline(output)
    assert summary["status"] == "STORED_LINK_ARITHMETIC_CERTIFIED_SYNTHETIC_ONLY"
    assert summary["link_cases"] == {"planned": 4, "valid": 4, "failed": 0, "abstained": 0}
    assert summary["physical_evidence"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }
    assert summary["epsilon_is_source_authenticated"] is False
    assert summary["su3_determinant_certified"] is False
    assert summary["operator_roundoff_certified"] is False
    protocol = json.loads((output / "protocol.json").read_text())
    for source in protocol["source_hashes"].values():
        live = hashlib.sha256((ROOT / source["path"]).read_bytes()).hexdigest()
        snap = hashlib.sha256((output / source["snapshot"]).read_bytes()).hexdigest()
        assert live == snap == source["sha256"]
    for relative, expected in protocol["input_hashes"].items():
        assert hashlib.sha256((output / relative).read_bytes()).hexdigest() == expected
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for relative, expected in artifacts.items():
        assert hashlib.sha256((output / relative).read_bytes()).hexdigest() == expected
    assert (output / "link_residual_to_guard.png").is_file()
    rows = list(__import__("csv").DictReader((output / "case_results.csv").open()))
    assert len(rows) == 4
    assert rows[0]["epsilon_binary64_upper"] == "0.0"
    assert float(rows[2]["epsilon_binary64_upper"]) > 0.0
