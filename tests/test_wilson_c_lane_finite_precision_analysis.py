import itertools

import numpy as np
import pytest

from tasks.wilson_loop import c_lane_open_development_diagnostic as cdiag


def _four_corner_draw_means(values, indices):
    means = values[indices].mean(axis=1)
    return np.stack(
        [means[:, 2, 2], means[:, 1, 1], means[:, 2, 1], means[:, 1, 2]],
        axis=-1,
    )


def _creutz_vertices(mu, eta):
    vertices = []
    for signs in itertools.product((-1.0, 1.0), repeat=4):
        corner = mu + np.asarray(signs) * eta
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
        for mu in mu_draws:
            vertices = _creutz_vertices(mu, eta)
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
