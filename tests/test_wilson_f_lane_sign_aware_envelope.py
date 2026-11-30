import csv
import hashlib
import json
import math

import numpy as np
import pytest

from tasks.wilson_loop.f_lane_sign_aware_envelope import (
    CORNER_ORDER,
    CORNER_SIGNS,
    propagate_sign_aware_absolute_force_budget,
    signed_interval,
    uniform_sign_aware_loop_cap,
)
from tasks.wilson_loop.f_lane_sign_aware_envelope_screen import build


def test_uniform_four_corner_interval_halves_legacy_triangle_radius():
    b = 0.03
    result = signed_interval([b] * 4)
    assert CORNER_ORDER == ("W36", "W35", "W26", "W25")
    assert CORNER_SIGNS == (-1, 1, 1, -1)
    assert result["lower"] == pytest.approx(-2 * b)
    assert result["upper"] == pytest.approx(2 * b)
    assert result["interval_half_width"] == pytest.approx(2 * b)
    assert result["absolute_radius"] == pytest.approx(2 * b)
    assert result["legacy_triangle_radius"] == pytest.approx(4 * b)


def test_nonuniform_corner_bounds_report_shifted_interval_and_absolute_radius():
    result = signed_interval([0.4, 0.1, 0.2, 0.1])
    assert result["lower"] == pytest.approx(-0.5)
    assert result["upper"] == pytest.approx(0.3)
    assert result["center"] == pytest.approx(-0.1)
    assert result["interval_half_width"] == pytest.approx(0.4)
    assert result["absolute_radius"] == pytest.approx(0.5)


def test_sign_aware_cap_closes_one_component_budget_without_certifying_physics():
    reference = 0.8
    cap = uniform_sign_aware_loop_cap(0.015, reference)
    result = propagate_sign_aware_absolute_force_budget(
        {"q": [cap] * 4, "h": [0.0] * 4, "x": [0.0] * 4},
        reference,
        component_fractions={"q": 0.015, "h": 0.015, "x": 0.01},
        model_fraction=1.0,
        statistical_fraction=1.0,
        total_fraction=1.0,
    )
    assert result["component_relative_absolute_radii"]["q"] == pytest.approx(0.015)
    assert result["component_gates_pass"]
    assert result["certified"] is False
    assert result["physical_score"] is None


@pytest.mark.parametrize(
    "bounds",
    [
        [0.1, 0.2, 0.3],
        [True, False, True, False],
        [0.1, -0.1, 0.2, 0.3],
        [0.1, math.inf, 0.2, 0.3],
        [0.1 + 0.2j, 0.2, 0.3, 0.4],
        ["0.1", "0.2", "0.3", "0.4"],
    ],
)
def test_corner_bounds_reject_invalid_shapes_or_lossy_values(bounds):
    with pytest.raises(ValueError):
        signed_interval(bounds)


def test_screen_writes_graph_text_denominators_and_bound_hashes(tmp_path):
    output = tmp_path / "sign-aware"
    summary = build(output)
    protocol = json.loads((output / "protocol.json").read_text())
    assert summary["planned"] == summary["valid"] == 20
    assert summary["failed"] == summary["abstained"] == 0
    assert summary["physical_score"] is None
    assert protocol["production_evidence"]["physical_measurement_denominator"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }
    assert protocol["contract_cap_case"]["candidate_gate_pass"] is False
    assert (output / "sign_aware_envelope.png").is_file()
    with (output / "sensitivity.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 20
    manifest = json.loads((output / "artifact_hashes.json").read_text())
    for relative, expected in manifest.items():
        assert hashlib.sha256((output / relative).read_bytes()).hexdigest() == expected
