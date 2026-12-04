from __future__ import annotations

import json
from fractions import Fraction

from tasks.pion_projection.ground_overlap_moment_box_screen import (
    DEFAULT_OUT,
    RELATIVE_RADII,
    _gap_lower_proof,
    _mass_support_proof,
    build,
)


def test_rational_energy_gap_proof_exceeds_selected_two_c_budget() -> None:
    proof = _gap_lower_proof()
    assert Fraction(proof["gap_lower"]) == Fraction(3, 4)
    assert Fraction(proof["cosh_0.9_upper"]) < Fraction(3, 2)
    assert Fraction(proof["cosh_0.15_lower"]) > Fraction(101, 100)
    assert Fraction(proof["gap_lower"]) > Fraction(58, 1000)


def test_rational_taylor_bounds_place_all_witness_nodes_inside_mass_support() -> None:
    proof = _mass_support_proof()
    assert Fraction(proof["cosh_0.1_upper"]) < Fraction(101, 100)
    assert Fraction(proof["cosh_3_lower"]) > 8


def test_radius_grid_is_centered_and_includes_nonzero_boxes() -> None:
    assert len(RELATIVE_RADII) == 6
    assert RELATIVE_RADII[0] == 0
    assert all(radius > 0 for radius in RELATIVE_RADII[1:])
    assert RELATIVE_RADII[-1] == 1
    assert DEFAULT_OUT.name == "ground_overlap_moment_box_witness_20261201_v1"


def test_report_carries_both_spectra_across_every_box_and_retains_physical_gate(tmp_path) -> None:
    output = tmp_path / "moment-box-report"
    summary = build(output)
    assert summary["scenarios"] == {
        "planned": 24, "valid": 24, "failed": 0, "abstained": 0,
    }
    assert summary["all_centered_boxes_retain_both_witnesses"] is True
    assert Fraction(summary["certified_ground_energy_gap_lower"]) > Fraction(
        summary["C_budget"]["two_sided_width"]
    )
    assert summary["physical_status"] == "NOT_READY/UNCERTIFIED"
    assert summary["physical_score"] is None
    assert summary["sealed_inputs"] == "closed"
    cases = json.loads((output / "cases.json").read_text())
    assert len(cases["cases"]) == 24
    assert len({row["eta"] for row in cases["cases"]}) == 4
    assert len({row["relative_radius"] for row in cases["cases"]}) == 6
    assert all(row["witness_pair_retained"] for row in cases["cases"])
