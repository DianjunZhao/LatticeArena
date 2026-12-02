"""Exact tests for budgeted complex q-Bernstein subdivision."""
from fractions import Fraction
import hashlib
import json
from pathlib import Path

from tasks.wilson_loop.f_lane_matrix_rational_dual import (
    verify_complex_matrix_rational_dual,
    verify_complex_matrix_rational_dual_subdivided,
)
from tasks.wilson_loop.f_lane_complex_matrix_rational_dual_subdivision_diagnostic import run


def _point(value):
    value = Fraction(value)
    return f"{value.numerator}/{value.denominator}"


def _complex_matrix(matrix):
    return [[{"re": _point(value), "im": "0"} for value in row] for row in matrix]


def _fixture(moment2_first_diagonal="1"):
    zero = [["0" for _ in range(3)] for _ in range(3)]
    identity = [["1" if i == j else "0" for j in range(3)] for i in range(3)]
    m2 = [row[:] for row in zero]
    m2[0][0] = moment2_first_diagonal
    moment_box = [_complex_matrix(identity), _complex_matrix(zero), _complex_matrix(m2), _complex_matrix(zero)]

    # z=(1/2 e_1, -e_1) in the two complex moment blocks gives
    # V^dagger Z_B V=(x-1/2)^2 E_11, whose whole-parent Bernstein hull
    # over [1/5,4/5] has a negative middle coefficient.
    z = [Fraction(0) for _ in range(6)]
    z[0], z[3] = Fraction(1, 2), Fraction(-1)
    zb = [[{"re": _point(z[i] * z[j]), "im": "0"} for j in range(6)] for i in range(6)]
    zc = [[{"re": "0", "im": "0"} for _ in range(6)] for _ in range(6)]
    return moment_box, zb, zc


def test_parent_bernstein_fails_but_exact_children_exclude_entire_cell():
    moments, zb, zc = _fixture()
    parent = verify_complex_matrix_rational_dual(
        moments, x_interval=["1/5", "4/5"], q_upper_by_kernel=["0", "0", "0"],
        z_b=zb, z_c=zc, lambdas=["0", "0", "0"],
    )
    assert parent["status"] == "UNRESOLVED_Q_PSD_NOT_PROVED"
    assert parent["max_phi_upper_exact"] == "-1/1"
    assert parent["q_matrix_bernstein_check"]["psd_proved_on_interval"] is False

    result = verify_complex_matrix_rational_dual_subdivided(
        moments, x_interval=["1/5", "4/5"], q_upper_by_kernel=["0", "0", "0"],
        z_b=zb, z_c=zc, lambdas=["0", "0", "0"], max_cells=8, max_depth=4,
    )
    assert result["status"] == "CERTIFIED_EXCLUSION"
    assert result["subdivision_denominator"] == {
        "planned_parent_cells": 1, "evaluated_cells": 3,
        "excluded_leaves": 2, "retained_leaves": 0, "budget_stop": 0,
    }
    assert [cell["x_interval_exact"] for cell in result["excluded_cells"]] == [
        ["1/5", "1/2"], ["1/2", "4/5"],
    ]
    assert all(cell["q_minimum_bernstein_coefficient_exact"] == "0/1"
               for cell in result["excluded_cells"])
    assert all(cell["phi_upper_exact"] == "-1/1" for cell in result["excluded_cells"])


def test_zero_margin_and_unvisited_children_remain_in_partition():
    moments, zb, zc = _fixture("0")
    zero = verify_complex_matrix_rational_dual_subdivided(
        moments, x_interval=["1/5", "4/5"], q_upper_by_kernel=["0", "0", "0"],
        z_b=zb, z_c=zc, lambdas=["0", "0", "0"], max_cells=8, max_depth=4,
    )
    assert zero["status"] == "UNRESOLVED_REGION_RETAINED"
    assert not zero["excluded_cells"]
    assert len(zero["retained_cells"]) == 2
    assert all(cell["reason"] == "NONNEGATIVE_OR_ZERO_DUAL_MARGIN" for cell in zero["retained_cells"])

    capped = verify_complex_matrix_rational_dual_subdivided(
        _fixture()[0], x_interval=["1/5", "4/5"], q_upper_by_kernel=["0", "0", "0"],
        z_b=_fixture()[1], z_c=_fixture()[2], lambdas=["0", "0", "0"],
        max_cells=1, max_depth=4,
    )
    assert capped["status"] == "UNRESOLVED_REGION_RETAINED"
    assert capped["subdivision_denominator"]["budget_stop"] == 2
    assert all(cell["reason"] == "BUDGET_STOP_UNVISITED" for cell in capped["retained_cells"])
    assert [cell["x_interval_exact"] for cell in capped["retained_cells"]] == [
        ["1/5", "1/2"], ["1/2", "4/5"],
    ]


def test_invalid_budget_and_max_depth_fail_closed():
    moments, zb, zc = _fixture()
    invalid = verify_complex_matrix_rational_dual_subdivided(
        moments, x_interval=["1/5", "4/5"], q_upper_by_kernel=["0", "0", "0"],
        z_b=zb, z_c=zc, lambdas=["0", "0", "0"], max_cells=0,
    )
    assert invalid["status"] == "ABSTAIN_COMPLEX_SUBDIVISION_INPUT"

    capped_depth = verify_complex_matrix_rational_dual_subdivided(
        moments, x_interval=["1/5", "4/5"], q_upper_by_kernel=["0", "0", "0"],
        z_b=zb, z_c=zc, lambdas=["0", "0", "0"], max_cells=8, max_depth=0,
    )
    assert capped_depth["status"] == "UNRESOLVED_REGION_RETAINED"
    assert capped_depth["retained_cells"][0]["reason"] == "MAX_DEPTH_Q_PSD_UNPROVED"
    assert capped_depth["retained_cells"][0]["x_interval_exact"] == ["1/5", "4/5"]


def test_subdivision_diagnostic_hashes_and_figure(tmp_path):
    output = tmp_path / "subdivision"
    summary = run(output)
    assert summary["scenario_denominator"] == {"planned": 4, "valid": 4, "failed": 0, "abstained": 0}
    assert summary["cases"]["subdivided"]["status"] == "CERTIFIED_EXCLUSION"
    assert (output / "subdivision_cells.png").is_file()
    for name, expected in json.loads((output / "source_hashes.json").read_text()).items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected
    for name, expected in json.loads((output / "artifact_hashes.json").read_text())["artifacts"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
