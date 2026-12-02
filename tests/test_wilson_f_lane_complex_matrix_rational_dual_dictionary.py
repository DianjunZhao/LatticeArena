"""Finite Gaussian-rational Gram dictionary tests."""
import hashlib
import json
from pathlib import Path

from tasks.wilson_loop.f_lane_matrix_rational_dual import (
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


def test_dictionary_diagnostic_hashes_and_plot(tmp_path):
    output = tmp_path / "complex-dictionary"
    summary = run(output)
    assert summary["scenario_denominator"] == {"planned": 4, "valid": 4, "failed": 0, "abstained": 0}
    assert summary["expanded_dictionary_sizes"] == {"support2": 726, "support3": 4246}
    assert (output / "dictionary_search.png").is_file()
    for name, expected in json.loads((output / "source_hashes.json").read_text()).items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected
    for name, expected in json.loads((output / "artifact_hashes.json").read_text())["artifacts"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
