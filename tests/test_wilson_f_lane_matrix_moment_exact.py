from fractions import Fraction as F

import pytest

from tasks.wilson_loop.f_lane_matrix_moment_exact import exact_matrix_moment_pencil


def _moment_add_scaled(base, scale, matrix):
    return [
        [base[i][j] + scale * matrix[i][j] for j in range(len(base))]
        for i in range(len(base))
    ]


def _positive_rational_fixture():
    x = F(4, 5)
    ground = [[F(1, 5), F(1, 20)], [F(1, 20), F(1, 10)]]
    excited = [
        (
            F(1, 2),
            [[F(2, 3), F(1, 10)], [F(1, 10), F(1, 2)]],
        ),
        (
            F(1, 5),
            [[F(1, 2), F(-1, 20)], [F(-1, 20), F(2, 5)]],
        ),
    ]
    moments = []
    for j in range(4):
        moment = [
            [x**j * ground[i][k] for k in range(2)]
            for i in range(2)
        ]
        for node, weight in excited:
            moment = _moment_add_scaled(moment, node**j, weight)
        moments.append(moment)
    return x, ground, moments


def test_exact_rational_positive_matrix_measure_passes_all_pencils():
    x, ground, moments = _positive_rational_fixture()
    result = exact_matrix_moment_pencil(
        moments, ground_node=x, ground_weight=ground
    )
    assert result["status"] == "EXACT_NECESSARY_FIXED_GROUND_PENCIL_PASS"
    assert all(row["psd"] for row in result["constraints"].values())
    assert result["constraints"]["B"]["principal_minor_count"] == 15
    assert result["certified"] is False


def test_exact_negative_control_finds_rational_principal_minor_witness():
    identity = [[F(1), F(0)], [F(0), F(1)]]
    off_diagonal = [[F(0), F(1, 10)], [F(1, 10), F(0)]]
    moments = [
        identity,
        [[F(1, 2), F(0)], [F(0), F(1, 2)]],
        [
            [F(1, 4), F(1, 10)],
            [F(1, 10), F(1, 4)],
        ],
        [[F(1, 8), F(0)], [F(0), F(1, 8)]],
    ]
    assert off_diagonal[0][1] == F(1, 10)
    result = exact_matrix_moment_pencil(
        moments, ground_node=F(1, 2), ground_weight=identity
    )
    assert result["status"] == "EXACT_FIXED_GROUND_PENCIL_FAIL"
    assert result["constraints"]["B"]["minimum_principal_minor"] == "-1/100"
    assert result["constraints"]["B"]["minimum_principal_minor_indices"] == [0, 3]


def test_exact_negative_control_diagonal_scalar_channels_still_pass():
    for channel in range(2):
        scalar = [
            [[moment[channel][channel]]]
            for moment in (
                [
                    [[F(1), F(0)], [F(0), F(1)]],
                    [[F(1, 2), F(0)], [F(0), F(1, 2)]],
                    [[F(1, 4), F(1, 10)], [F(1, 10), F(1, 4)]],
                    [[F(1, 8), F(0)], [F(0), F(1, 8)]],
                ]
            )
        ]
        result = exact_matrix_moment_pencil(
            scalar, ground_node="1/2", ground_weight=[[1]]
        )
        assert result["status"] == "EXACT_NECESSARY_FIXED_GROUND_PENCIL_PASS"


@pytest.mark.parametrize(
    "moments,x,ground,match",
    [
        (
            [[[1.0]] for _ in range(4)],
            "1/2",
            [[1]],
            "rational string",
        ),
        (
            [[[1, 0], [0, 1]] for _ in range(4)],
            "1/2",
            [[1, 1], [0, 1]],
            "symmetric",
        ),
        (
            [[[1]] for _ in range(4)],
            "1/2",
            [[-1]],
            "positive semidefinite",
        ),
        (
            [[[1]] for _ in range(4)],
            "0",
            [[1]],
            "ground_node",
        ),
    ],
)
def test_exact_checker_rejects_float_or_malformed_candidate(
    moments, x, ground, match
):
    with pytest.raises(ValueError, match=match):
        exact_matrix_moment_pencil(
            moments, ground_node=x, ground_weight=ground
        )
