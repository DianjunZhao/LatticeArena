from __future__ import annotations

from fractions import Fraction
from pathlib import Path

import pytest

from tasks.pion_projection.ground_overlap_alias_threshold_diagnostic import build



@pytest.fixture(scope="module")
def overlap_alias_report(tmp_path_factory):
    output = tmp_path_factory.mktemp("overlap-alias") / "report"
    return output, build(output)


def test_inclusive_overlap_floor_threshold_is_exact_for_saved_alias_pair(overlap_alias_report):
    _, result = overlap_alias_report

    threshold = result["minimum_strict_eta_to_exclude_saved_alias"]
    assert Fraction(threshold["threshold"]) == Fraction(1, 32)
    rows = {Fraction(row["eta_floor"]): row for row in result["eta_sensitivity"]}
    assert rows[Fraction(1, 32)]["alternative_alias_allowed"] is True
    assert rows[Fraction(17, 512)]["alternative_alias_allowed"] is False
    assert rows[Fraction(17, 512)]["base_witness_allowed"] is True
    assert rows[Fraction(1, 4)]["base_witness_allowed"] is True
    assert rows[Fraction(5, 16)]["base_witness_allowed"] is False
    assert result["witness"]["moments_m0_to_m3_equal_exactly"] is True


def test_alias_width_and_n4000_score_gate_are_distinct_constraints(overlap_alias_report):
    _, result = overlap_alias_report

    mass = result["mass_budget"]
    assert mass["alias_ground_energy_gap"] > mass["allowed_two_sided_width"]
    assert mass["alias_gap_over_allowed_width"] > 4.0
    gate = result["score_chain_midpoint_gate"]
    assert gate["minimum_blocks_to_exceed_strict_threshold"] == 4036
    n4000, n4036 = gate["rows"]
    assert n4000["planned_blocks"] == 4000
    assert n4000["adaptive_lcb_ceiling"] < n4000["strict_threshold"]
    assert n4036["adaptive_lcb_ceiling"] > n4036["strict_threshold"]
    assert result["formula_scenario_denominators"]["physical_anchor_and_score_evidence"] == {
        "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
    }
    assert result["physical_score"] is None
