import itertools

import numpy as np
import pytest

from tasks.wilson_loop import c_lane_open_development_diagnostic as cdiag
from tasks.wilson_loop.c_lane_finite_precision_support import (
    canonical_mean_enclosure,
    dyadic_mean_enclosures,
)


def _four_corner_draw_means(values, indices):
    means = values[indices].mean(axis=1)
    return np.stack(
        [means[:, 2, 2], means[:, 1, 1], means[:, 2, 1], means[:, 1, 2]],
        axis=-1,
    )


def _creutz_vertices_from_box(lower, upper):
    vertices = []
    for choices in itertools.product((0, 1), repeat=4):
        corner = np.asarray([
            upper[index] if choices[index] else lower[index]
            for index in range(4)
        ])
        vertices.append(
            -np.log(corner[0]) - np.log(corner[1])
            + np.log(corner[2]) + np.log(corner[3])
        )
    return np.asarray(vertices)


def test_drawwise_signed_log_envelope_contains_every_box_vertex_and_quantile(monkeypatch):
    monkeypatch.setattr(cdiag, "BLOCK_LENGTHS", (2, 4))
    monkeypatch.setattr(cdiag, "N_DRAWS", 64)
    values = np.random.default_rng(32026).uniform(0.22, 0.71, size=(11, 4, 5))
    eta_by_corner = {"W36": 0.0011, "W25": 0.0007, "W35": 0.0018, "W26": 0.0013}
    eta = np.asarray([eta_by_corner[name] for name in ("W36", "W25", "W35", "W26")])
    analysis_error = 0.0002
    result = cdiag.analyze(
        values, seed_base=1234,
        pointwise_error_by_corner=eta_by_corner,
        analysis_arithmetic_error_upper=analysis_error,
    )
    rows = {row["block_length"]: row for row in result[3]}
    qlo, qhi = cdiag.ALPHA_LANE / 2, 1 - cdiag.ALPHA_LANE / 2

    for length in cdiag.BLOCK_LENGTHS:
        indices = cdiag.circular_block_indices(
            len(values), length, cdiag.N_DRAWS, 1234 + length,
        )
        mu_draws = _four_corner_draw_means(values, indices)
        row = rows[length]
        lower_expected = []
        upper_expected = []
        for draw, _mu in enumerate(mu_draws):
            corner_lower = []
            corner_upper = []
            for corner, (r_index, t_index) in enumerate(((2, 2), (1, 1), (2, 1), (1, 2))):
                mean_lower, mean_upper = dyadic_mean_enclosures(
                    values[:, r_index, t_index], indices[draw:draw + 1],
                )
                lower_mean, upper_mean = canonical_mean_enclosure(
                    mean_lower[0], mean_upper[0], eta[corner],
                )
                corner_lower.append(lower_mean)
                corner_upper.append(upper_mean)
            vertices = _creutz_vertices_from_box(corner_lower, corner_upper)
            lower_expected.append(float(vertices.min() - analysis_error))
            upper_expected.append(float(vertices.max() + analysis_error))
            assert lower_expected[-1] <= float(vertices.min())
            assert upper_expected[-1] >= float(vertices.max())
        assert row["lower"] <= np.quantile(lower_expected, qlo, method="linear")
        assert row["upper"] >= np.quantile(upper_expected, qhi, method="linear")


@pytest.mark.parametrize(
    "pointwise_error",
    [
        {"W36": 0.1, "W25": 0.1, "W35": 0.1},
        {"W36": "0.1", "W25": 0.1, "W35": 0.1, "W26": 0.1},
        {"W36": -0.1, "W25": 0.1, "W35": 0.1, "W26": 0.1},
        {"W36": True, "W25": 0.1, "W35": 0.1, "W26": 0.1},
    ],
)
def test_corner_error_receipt_input_rejects_missing_or_non_numeric_values(pointwise_error):
    values = np.full((4, 4, 5), 0.4, dtype=np.float64)
    with pytest.raises(ValueError):
        cdiag.analyze(values, pointwise_error_by_corner=pointwise_error)


def test_exact_zero_mean_is_not_admitted_by_positive_log_mask(monkeypatch):
    monkeypatch.setattr(cdiag, "BLOCK_LENGTHS", (2,))
    monkeypatch.setattr(cdiag, "N_DRAWS", 8)
    values = np.full((4, 4, 5), 0.4, dtype=np.float64)
    values[:, 2, 2] = [0.5, -(2.0**-55), -0.5, 2.0**-55]
    assert values[:, 2, 2].mean() > 0.0
    result = cdiag.analyze(values, seed_base=5)
    assert result[2] is False
    assert result[1] is None
    assert result[-1] is False


def test_positive_exact_mean_rounded_to_zero_stays_log_valid(monkeypatch):
    monkeypatch.setattr(cdiag, "BLOCK_LENGTHS", (3,))
    monkeypatch.setattr(cdiag, "N_DRAWS", 8)
    values = np.full((3, 4, 5), 0.4, dtype=np.float64)
    values[:, 2, 2] = [0.5, 2.0**-55, -0.5]
    assert values[:, 2, 2].mean() == 0.0
    result = cdiag.analyze(values, seed_base=5)
    assert result[2] is True
    assert result[1] is not None and np.isfinite(result[1])
    assert result[3][0]["valid_draws"] == cdiag.N_DRAWS


def test_ambiguous_canonical_mean_fails_closed(monkeypatch):
    monkeypatch.setattr(cdiag, "BLOCK_LENGTHS", (2,))
    monkeypatch.setattr(cdiag, "N_DRAWS", 8)
    values = np.full((4, 4, 5), 0.4, dtype=np.float64)
    values[:, 2, 2] = 0.005
    errors = {name: 0.0 for name in ("W36", "W25", "W35", "W26")}
    errors["W36"] = 0.01
    result = cdiag.analyze(values, pointwise_error_by_corner=errors)
    assert result[2] is False
    assert result[3][0]["point_sign_ambiguous"] is True
    assert result[-1] is False
