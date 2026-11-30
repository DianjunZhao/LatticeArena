import hashlib
import json
from pathlib import Path

import pytest

from tasks.wilson_loop.f_lane_three_time_moment_force_diagnostic import (
    Q_UPPER_GRID,
    TRUE_FORCE,
    _two_state_moment_boxes,
)
from tasks.wilson_loop.f_lane_three_time_moment_force_interval import (
    ground_force_interval_from_three_time_moments_iv,
)
from tasks.wilson_loop.f_lane_three_time_moment_force_interval_diagnostic import build


ROOT = Path(__file__).resolve().parents[1]


def test_interval_moment_force_contains_two_state_truth_and_abstains_on_invalid_boxes():
    r_boxes, v_boxes, _ = _two_state_moment_boxes()
    for q_upper in Q_UPPER_GRID:
        result = ground_force_interval_from_three_time_moments_iv(
            r_boxes, v_boxes, [q_upper, q_upper], precision_dps=60,
        )
        assert result["status"] == "CONDITIONAL_POSITIVE_SPECTRUM_FORCE_INTERVAL"
        low, high = result["ground_force_interval"]
        assert low <= TRUE_FORCE <= high
        assert result["physical_score"] is None

    inconsistent = ground_force_interval_from_three_time_moments_iv(
        [[0.60, 0.60], [0.60, 0.60]],
        [[0.20, 0.20], [0.20, 0.20]],
        [0.1, 0.1],
    )
    assert inconsistent["status"] == "ABSTAIN_INCONSISTENT_FIRST_SECOND_MOMENT_BOX"
    with pytest.raises(ValueError, match="stencil pair"):
        ground_force_interval_from_three_time_moments_iv(
            r_boxes, v_boxes, [0.1, 0.1], radii=(2, 4),
        )


def test_interval_force_report_hashes_and_claim_boundary(tmp_path):
    output = build(tmp_path / "wilson-interval")
    summary = json.loads((output / "summary.json").read_text())
    assert all(row["interval_contains_truth"] for row in summary["scan"])
    assert summary["denominators"]["physical_evidence"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }
    protocol = json.loads((output / "protocol.json").read_text())
    for path, expected in protocol["source_hashes"].items():
        assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == expected
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, expected in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    assert (output / "force_interval_binary64_vs_iv.png").is_file()
    assert "does not convert the synthetic ratio boxes into confidence intervals" in (
        output / "README.md"
    ).read_text()
