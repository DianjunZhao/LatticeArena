from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path

import pytest

from tasks.pion_projection.independent_run_hoeffding import (
    adaptive_upper_support,
    analyze_independent_runs,
    required_equal_weight_runs,
    weighted_hoeffding_radius,
    write_diagnostic,
)


def _run(run_id, blocks):
    return {
        "run_id": run_id,
        "planned_blocks": len(blocks),
        "blocks": blocks,
    }


def test_target_adaptive_support_and_best_case_cluster_count_match_frozen_example():
    assert adaptive_upper_support(0.5) == 0.25
    assert required_equal_weight_runs(0.5, mean_lower_scenario=0.25) == 63
    assert required_equal_weight_runs(
        0.5, mean_lower_scenario=0.25, anchor_common_bias_upper=0.05,
    ) == 112
    assert required_equal_weight_runs(0.5, mean_lower_scenario=0.15) == 252
    assert required_equal_weight_runs(0.5, mean_lower_scenario=0.05) is None


def test_unequal_complete_run_weights_use_planned_block_fractions():
    result = weighted_hoeffding_radius(
        [10, 20], score_upper=0.25, alpha=0.04,
    )
    expected = 1.25 * math.sqrt(math.log(25) * 5 / 18)

    assert result["effective_independent_run_count"] == pytest.approx(1.8)
    assert result["sum_squared_weights"] == pytest.approx(5 / 9)
    assert result["radius"] == pytest.approx(expected)


def test_complete_run_lcb_keeps_explicit_failures_at_minus_one():
    records = [
        _run("run-a", [
            {"status": "valid", "score": 0.2},
            {"status": "valid", "score": -0.1},
        ]),
        _run("run-b", [{"status": "failed", "score": None}]),
    ]

    result = analyze_independent_runs(records, target=0.5)

    assert result["status"] == "CONDITIONAL_BOUND_COMPUTED"
    assert result["weights"] == pytest.approx([2 / 3, 1 / 3])
    assert result["run_means_with_failed_blocks_coded_minus_one"] == pytest.approx([0.05, -1.0])
    assert result["weighted_run_mean"] == pytest.approx(-0.3)
    assert result["block_denominators"] == {
        "unit": "planned_scored_block", "planned": 3,
        "valid": 2, "failed": 1, "abstained": 0,
    }
    assert result["run_denominators"]["planned"] == result["run_denominators"]["valid"] == 2
    assert result["independence_authenticated"] is False
    assert result["anchor_bridge_authenticated"] is False
    assert result["physical_score"] is None


@pytest.mark.parametrize("mutation", ["missing_block", "abstained_block", "duplicate_run", "outside_support"])
def test_incomplete_or_invalid_runs_abstain_instead_of_becoming_independent_clusters(mutation):
    records = [
        _run("run-a", [{"status": "valid", "score": 0.1}]),
        _run("run-b", [{"status": "valid", "score": 0.1}]),
    ]
    records = deepcopy(records)
    if mutation == "missing_block":
        records[1]["blocks"] = []
    elif mutation == "abstained_block":
        records[1]["blocks"][0] = {"status": "abstained", "score": None}
    elif mutation == "duplicate_run":
        records[1]["run_id"] = records[0]["run_id"]
    elif mutation == "outside_support":
        records[1]["blocks"][0]["score"] = 0.3

    result = analyze_independent_runs(records, target=0.5)

    assert result["status"] == "ABSTAIN_INDEPENDENT_RUN_INPUT"
    assert result["conditional_bound"] is None
    assert result["certified"] is False


def test_planning_artifact_binds_source_and_output_hashes(tmp_path):
    output = tmp_path / "diagnostic"
    summary = write_diagnostic(output)
    assert len(summary["source_sha256"]) == 64
    hashes = json.loads((output / "artifact_hashes.json").read_text())
    for name, digest in hashes.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    assert Path(output / "README.md").exists()
