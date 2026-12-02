from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from tasks.wilson_loop.c_lane_fixed_midpoint_pilot_diagnostic import build
from tasks.wilson_loop.c_lane_projection_taylor import (
    FIXED_MIDPOINT_PILOT,
    SIGNS,
    creutz_projection_taylor_interval,
    creutz_projection_taylor_interval_fixed_midpoint_pilot,
)


def _kwargs():
    means = np.asarray([0.238, 0.194, 0.213, 0.169])
    g = SIGNS / np.asarray(FIXED_MIDPOINT_PILOT)
    projected = float(np.dot(g, means))
    path_hash = hashlib.sha256(b"fixed pilot test path").hexdigest()
    return {
        "loop_mean_bounds": np.column_stack((means - 0.004, means + 0.004)),
        "projected_mean_interval": [projected - 0.0015, projected + 0.0015],
        "projected_second_moment_upper": 0.018,
        "mean_path_sha256": path_hash,
        "projection_path_sha256": path_hash,
        "second_moment_path_sha256": path_hash,
        "second_moment_receipt_sha256": hashlib.sha256(b"U2 test receipt").hexdigest(),
        "alpha_lane": 0.025,
        "initial_law_tv_bound": 0.001,
    }


def test_fixed_wrapper_matches_generic_reducer_and_has_zero_pilot_samples():
    fixed = creutz_projection_taylor_interval_fixed_midpoint_pilot(**_kwargs())
    generic = creutz_projection_taylor_interval(
        pilot=FIXED_MIDPOINT_PILOT,
        pilot_independent_from_scored_path=True,
        **_kwargs(),
    )
    assert fixed["pilot"] == [0.25] * 4
    assert fixed["pilot_policy"] == "predeclared_midpoint_of_normalized_SU3_trace_support"
    assert fixed["pilot_observations_used"] == 0
    assert fixed["g_dot_p_interval"] == pytest.approx([0.0, 0.0], abs=1e-14)
    assert fixed["status"] == generic["status"]
    assert fixed["intersection_interval"] == pytest.approx(generic["intersection_interval"])
    assert fixed["physical_score"] is None and not fixed["certified"]


def test_fixed_wrapper_rejects_pilot_override():
    kwargs = _kwargs()
    kwargs["pilot"] = [0.2] * 4
    with pytest.raises(ValueError, match="does not accept pilot overrides"):
        creutz_projection_taylor_interval_fixed_midpoint_pilot(**kwargs)


def test_fixed_pilot_report_has_text_figure_and_matching_hashes(tmp_path):
    output = tmp_path / "fixed-pilot-report"
    summary = build(output)
    assert summary["classification"] == "SYNTHETIC_FIXED_PILOT_INTERVAL_COMPARISON_NOT_COVERAGE"
    assert summary["scenario_denominator"] == {
        "planned": 2, "valid": 2, "failed": 0, "abstained": 0,
    }
    assert summary["physical_evidence_denominator"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }
    assert (output / "pilot_interval_width.png").is_file()
    assert "p_i=1/4" in (output / "README.md").read_text()
    manifest = json.loads((output / "artifact_hashes.json").read_text())["artifacts"]
    assert len(manifest) >= 10
    for relative, expected in manifest.items():
        actual = hashlib.sha256((output / relative).read_bytes()).hexdigest()
        assert actual == expected, relative
    protocol = json.loads((output / "protocol.json").read_text())
    root = Path(__file__).resolve().parents[1]
    for relative, expected in protocol["source_hashes"].items():
        actual = hashlib.sha256((root / relative).read_bytes()).hexdigest()
        assert actual == expected, relative
    assert summary["physical_score"] is None
