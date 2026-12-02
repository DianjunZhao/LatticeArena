"""Finite Gaussian-rational Gram dictionary tests."""
from fractions import Fraction
import hashlib
import json
from pathlib import Path

from tasks.wilson_loop.f_lane_matrix_rational_dual import (
    complex_entry_outer_box_from_vertices,
    finite_complex_matrix_dual_dictionary,
    propose_complex_matrix_rational_dual_exclusion,
)
from tasks.wilson_loop.f_lane_complex_matrix_rational_dual_dictionary_diagnostic import run


def _imaginary_cross_moments():
    diagonals = ("1", "1/2", "1/4", "1/8")
    moments = []
    for diagonal in diagonals:
        moments.append([
            [{"re": diagonal if i == j else "0", "im": "0"} for j in range(3)]
            for i in range(3)
        ])
    moments[2][0][1] = {"re": "0", "im": "1/10"}
    moments[2][1][0] = {"re": "0", "im": "-1/10"}
    return moments


def test_support_two_gaussian_dictionary_is_finite_and_unique():
    candidates = finite_complex_matrix_dual_dictionary("expanded_support2")
    signatures = {
        (tuple(tuple((entry["re"], entry["im"]) for entry in row)
               for key in ("z_b", "z_c") for row in candidate[key]),
         tuple(candidate["lambdas"]))
        for candidate in candidates
    }
    assert len(candidates) == 726
    assert len(signatures) == 726
    assert all(candidate["gram_support"] <= 2
               for candidate in candidates if "gram_support" in candidate)
    assert candidates[:3] == finite_complex_matrix_dual_dictionary("compact")

    support3 = finite_complex_matrix_dual_dictionary("expanded_support3")
    signatures3 = {
        (tuple(tuple((entry["re"], entry["im"]) for entry in row)
               for key in ("z_b", "z_c") for row in candidate[key]),
         tuple(candidate["lambdas"]))
        for candidate in support3
    }
    assert len(support3) == 4246
    assert len(signatures3) == 4246
    assert all(candidate["gram_support"] <= 3
               for candidate in support3 if "gram_support" in candidate)
    del support3


def test_expanded_proposer_finds_imaginary_witness_and_caps_keep_unvisited():
    moments = _imaginary_cross_moments()
    full = propose_complex_matrix_rational_dual_exclusion(
        moments, x_interval=["49/100", "51/100"], q_upper_by_kernel=["0", "0", "0"],
        dictionary_profile="expanded_support2",
    )
    assert full["status"] == "CERTIFIED_EXCLUSION"
    assert full["candidate_profile"] == "expanded_support2"
    assert full["certificate_check"]["max_phi_upper_exact"] == "-3/16"
    assert full["candidate_denominator"]["planned"] == 726
    assert full["candidate_denominator"]["early_certificate_stop"] > 0

    capped = propose_complex_matrix_rational_dual_exclusion(
        moments, x_interval=["49/100", "51/100"], q_upper_by_kernel=["0", "0", "0"],
        dictionary_profile="expanded_support2", max_candidates=1,
    )
    assert capped["status"] == "UNRESOLVED_REGION_RETAINED"
    assert capped["candidate_denominator"]["budget_stop"] == 725
    assert capped["candidate_denominator"]["abstained"] == 725

    support3 = propose_complex_matrix_rational_dual_exclusion(
        moments, x_interval=["49/100", "51/100"], q_upper_by_kernel=["0", "0", "0"],
        dictionary_profile="expanded_support3",
    )
    assert support3["status"] == "CERTIFIED_EXCLUSION"
    assert support3["candidate_denominator"]["planned"] == 4246
    assert support3["candidate_denominator"]["evaluated"] == 2
    assert support3["candidate_denominator"]["early_certificate_stop"] == 4244

    support3_cap = propose_complex_matrix_rational_dual_exclusion(
        moments, x_interval=["49/100", "51/100"], q_upper_by_kernel=["0", "0", "0"],
        dictionary_profile="expanded_support3", max_candidates=1,
    )
    assert support3_cap["candidate_denominator"]["planned"] == 4246
    assert support3_cap["candidate_denominator"]["budget_stop"] == 4245


def test_rational_support_two_grid_adds_half_gaussian_coordinates():
    candidates = finite_complex_matrix_dual_dictionary("expanded_rational_support2")
    signatures = {
        (tuple(tuple((entry["re"], entry["im"]) for entry in row)
               for key in ("z_b", "z_c") for row in candidate[key]),
         tuple(candidate["lambdas"]))
        for candidate in candidates
    }
    assert len(candidates) == 4026
    assert len(signatures) == 4026
    assert all(candidate["gram_support"] <= 2
               for candidate in candidates if "gram_support" in candidate)
    rational_entries = [
        entry
        for candidate in candidates
        for matrix_name in ("z_b", "z_c")
        for row in candidate[matrix_name]
        for entry in row
    ]
    assert any(entry["re"] in {"1/2", "-1/2", "1/4", "-1/4"}
               or entry["im"] in {"1/2", "-1/2", "1/4", "-1/4"}
               for entry in rational_entries)

    moments = _imaginary_cross_moments()
    full = propose_complex_matrix_rational_dual_exclusion(
        moments, x_interval=["49/100", "51/100"], q_upper_by_kernel=["0", "0", "0"],
        dictionary_profile="expanded_rational_support2",
    )
    assert full["status"] == "CERTIFIED_EXCLUSION"
    assert full["candidate_denominator"]["planned"] == 4026
    assert full["certificate_check"]["max_phi_upper_exact"] == "-3/16"
    capped = propose_complex_matrix_rational_dual_exclusion(
        moments, x_interval=["49/100", "51/100"], q_upper_by_kernel=["0", "0", "0"],
        dictionary_profile="expanded_rational_support2", max_candidates=1,
    )
    assert capped["candidate_denominator"]["budget_stop"] == 4025


def test_correlated_re_im_vertices_expand_only_to_a_sound_axis_box():
    # The caller-provided convex hull is the segment Re+Im=1/10.  Its
    # componentwise box includes extra points, so it is conservative but loses
    # the negative Re/Im correlation.
    outer = complex_entry_outer_box_from_vertices([
        {"re": "0", "im": "1/10"},
        {"re": "1/10", "im": "0"},
    ])
    assert outer == {"re": ["0/1", "1/10"], "im": ["0/1", "1/10"]}
    for t in ("0", "1/4", "1/2", "3/4", "1"):
        t = Fraction(t)
        real = t / 10
        imaginary = (1 - t) / 10
        assert Fraction(outer["re"][0]) <= real <= Fraction(outer["re"][1])
        assert Fraction(outer["im"][0]) <= imaginary <= Fraction(outer["im"][1])
    # The axis box contains (0,0), which is outside the supplied segment;
    # dependence is widened away rather than silently treated as known.
    assert Fraction(outer["re"][0]) == Fraction(0)
    assert Fraction(outer["im"][0]) == Fraction(0)

    try:
        complex_entry_outer_box_from_vertices([{"re": 0.0, "im": "0"}])
    except ValueError as exc:
        assert "floats are not accepted" in str(exc)
    else:
        raise AssertionError("float coordinates must fail closed")


def test_dictionary_diagnostic_hashes_and_plot(tmp_path):
    output = tmp_path / "complex-dictionary"
    summary = run(output)
    assert summary["scenario_denominator"] == {"planned": 7, "valid": 7, "failed": 0, "abstained": 0}
    assert summary["expanded_dictionary_sizes"] == {
        "integer_support2": 726,
        "integer_support3": 4246,
        "rational_support2": 4026,
    }
    assert summary["cases"]["expanded_rational_support2"]["phi_upper_exact"] == "-3/16"
    assert summary["cases"]["rational_support2_cap_1"]["candidate_denominator"]["budget_stop"] == 4025
    cross = summary["rational_subdivision_cross_check"]
    assert cross["parent"] == {
        "status": "UNRESOLVED_Q_PSD_NOT_PROVED",
        "phi_upper_exact": "-3/5",
        "minimum_bernstein_coefficient_exact": "-9/125",
    }
    assert cross["subdivided"]["status"] == "CERTIFIED_EXCLUSION"
    assert cross["subdivided"]["denominator"] == {
        "planned_parent_cells": 1, "evaluated_cells": 3,
        "excluded_leaves": 2, "retained_leaves": 0, "budget_stop": 0,
    }
    assert cross["cap_1"]["denominator"]["budget_stop"] == 2
    assert len(cross["cap_1"]["retained_cells"]) == 2
    assert (output / "dictionary_search.png").is_file()
    for name, expected in json.loads((output / "source_hashes.json").read_text()).items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected
    for name, expected in json.loads((output / "artifact_hashes.json").read_text())["artifacts"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
