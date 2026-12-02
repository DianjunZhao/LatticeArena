"""Tests for finite-dictionary Wilson F exact-rational dual proposal."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from tasks.wilson_loop.f_lane_rational_dual_certificate import verify_rational_dual_exclusion
from tasks.wilson_loop.f_lane_rational_dual_proposer import (
    propose_rational_dual_exclusion,
)
from tasks.wilson_loop.f_lane_rational_dual_proposer_diagnostic import run


INCOMPATIBLE = [["1/2", "3/5"], ["1/10", "1/5"], ["0", "1/10"]]
POSITIVE = [["1/5", "1/5"], ["1/25", "1/25"], ["1/125", "1/125"]]


def test_finite_dictionary_finds_and_exact_reader_accepts_incompatible_box():
    result = propose_rational_dual_exclusion(
        INCOMPATIBLE, x_interval=["1/10", "1/5"], q_upper_at_t5="1",
    )
    assert result["status"] == "CERTIFIED_EXCLUSION"
    cert = result["certificate"]
    replay = verify_rational_dual_exclusion(
        INCOMPATIBLE, x_interval=["1/10", "1/5"], q_upper_at_t5="1",
        z_b=cert["z_b"], z_c=cert["z_c"],
    )
    assert replay["certified_exclusion"] is True
    assert Fraction(replay["max_pairing_upper_exact"]) < 0
    assert result["candidate_denominator"]["valid"] >= 1
    denominator = result["candidate_denominator"]
    assert denominator["planned"] == denominator["valid"] + denominator["failed"] + denominator["abstained"]
    assert denominator["early_certificate_stop"] == denominator["abstained"]
    assert denominator["budget_stop"] == 0
    assert result["mathematical_exclusion_verified"] is True
    assert result["physical_evidence_certified"] is False


def test_feasible_ground_node_is_never_excluded_by_verified_witness():
    result = propose_rational_dual_exclusion(
        POSITIVE, x_interval=["1/5", "1/5"], q_upper_at_t5="1/2",
    )
    assert result["status"] == "UNRESOLVED_REGION_RETAINED"
    assert result["certified_exclusion"] is False
    assert result["candidate_denominator"]["budget_stop"] == 0
    assert result["candidate_denominator"]["planned"] == 2635
    assert result["candidate_denominator"]["valid"] == 2635
    assert Fraction(result["best_max_pairing_upper_exact"]) >= 0


def test_budget_stop_keeps_box_and_counts_unvisited_candidates():
    result = propose_rational_dual_exclusion(
        INCOMPATIBLE, x_interval=["1/10", "1/5"], q_upper_at_t5="1",
        max_candidates=1,
    )
    assert result["status"] == "UNRESOLVED_REGION_RETAINED"
    assert result["candidate_denominator"]["evaluated"] == 1
    assert result["candidate_denominator"]["budget_stop"] == (
        result["candidate_denominator"]["planned"] - 1
    )
    assert result["candidate_denominator"]["early_certificate_stop"] == 0
    assert result["best_max_pairing_upper_exact"] is not None


def test_bad_input_or_invalid_budget_abstains_without_exclusion():
    bad_box = propose_rational_dual_exclusion(
        [["1/2", "11/10"], ["0", "1/2"], ["0", "1/2"]],
        x_interval=["1/10", "1/5"], q_upper_at_t5="1",
    )
    bad_budget = propose_rational_dual_exclusion(
        INCOMPATIBLE, x_interval=["1/10", "1/5"], q_upper_at_t5="1",
        max_candidates=0,
    )
    assert bad_box["status"] == "ABSTAIN_PROPOSER_INPUT"
    assert bad_budget["status"] == "ABSTAIN_PROPOSER_BUDGET"
    assert bad_box["certified_exclusion"] is False
    assert bad_budget["certified_exclusion"] is False
    assert bad_budget["candidate_denominator"]["unvisited_due_to_invalid_request"] == (
        bad_budget["candidate_denominator"]["planned"]
    )


def test_proposer_diagnostic_artifact_and_source_hashes(tmp_path):
    output = tmp_path / "proposer"
    summary = run(output)
    assert summary["cases"]["known_incompatible"]["status"] == "CERTIFIED_EXCLUSION"
    assert summary["cases"]["positive_ground_node"]["status"] == "UNRESOLVED_REGION_RETAINED"
    assert summary["cases"]["budget_stop"]["status"] == "UNRESOLVED_REGION_RETAINED"
    denominator = summary["aggregate_candidate_denominator"]
    assert denominator["planned"] == denominator["valid"] + denominator["failed"] + denominator["abstained"]
    assert denominator["budget_stop"] == 2634
    assert denominator["early_certificate_stop"] == 2617
    assert denominator["budget_stop"] + denominator["early_certificate_stop"] == denominator["abstained"]
    assert (output / "proposal_outcomes.png").is_file()
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, expected in artifacts["artifacts"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    sources = json.loads((output / "source_hashes.json").read_text())
    for name, expected in sources.items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected
