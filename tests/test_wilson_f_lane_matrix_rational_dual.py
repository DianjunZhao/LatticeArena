"""Exact synthetic tests for the real-symmetric 3x3 F-lane dual prototype."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from tasks.wilson_loop.f_lane_matrix_rational_dual import (
    _integer_directions,
    finite_matrix_dual_dictionary,
    propose_matrix_rational_dual_exclusion,
    verify_matrix_rational_dual,
)
from tasks.wilson_loop.f_lane_matrix_rational_dual_diagnostic import run


def _moment_sequence(off_diagonal="0"):
    identity = [["1" if i == j else "0" for j in range(3)] for i in range(3)]
    half = [["1/2" if i == j else "0" for j in range(3)] for i in range(3)]
    quarter = [["1/4" if i == j else "0" for j in range(3)] for i in range(3)]
    eighth = [["1/8" if i == j else "0" for j in range(3)] for i in range(3)]
    second = [row[:] for row in quarter]
    second[0][1] = second[1][0] = off_diagonal
    return [identity, half, second, eighth]


def test_cross_channel_dual_excludes_cell_and_outer_box_exactly():
    moments = _moment_sequence("1/10")
    # The [1,2] cross-channel moment is uncertain but remains bounded away
    # from zero; the supremum selects its lower endpoint exactly.
    moments[2][0][1] = moments[2][1][0] = ["1/20", "1/10"]
    result = propose_matrix_rational_dual_exclusion(
        moments, x_interval=["49/100", "51/100"], q_upper_by_kernel=["0", "0", "0"],
    )
    assert result["status"] == "CERTIFIED_EXCLUSION"
    assert result["certificate"]["candidate_id"] == "cross_channel_rank1"
    assert result["certificate_check"]["max_phi_upper_exact"] == "-7/80"
    assert result["certificate_check"]["q_matrix_bernstein_check"]["psd_proved_on_interval"]
    denominator = result["candidate_denominator"]
    assert denominator["planned"] == denominator["valid"] + denominator["failed"] + denominator["abstained"]
    assert denominator["early_certificate_stop"] == 1
    assert denominator["budget_stop"] == 0


def test_q_multiplier_excludes_interval_and_semidefinite_endpoint_is_allowed():
    result = propose_matrix_rational_dual_exclusion(
        _moment_sequence(), x_interval=["7/10", "4/5"], q_upper_by_kernel=["0", "0", "0"],
    )
    assert result["status"] == "CERTIFIED_EXCLUSION"
    assert result["certificate"]["candidate_id"] == "kernel1_q_multiplier"
    check = result["certificate_check"]
    assert check["max_phi_upper_exact"] == "-3/25"
    assert check["q_matrix_bernstein_check"]["minimum_bernstein_coefficient_exact"] == "0/1"
    assert check["q_matrix_bernstein_check"]["psd_proved_on_interval"] is True


def test_positive_spectral_node_is_retained_and_boundary_zero_is_not_exclusion():
    result = propose_matrix_rational_dual_exclusion(
        _moment_sequence(), x_interval=["9/20", "11/20"], q_upper_by_kernel=["0", "0", "0"],
    )
    assert result["status"] == "UNRESOLVED_REGION_RETAINED"
    assert result["best_admissible_phi_upper_exact"] == "1/16"
    assert result["candidate_denominator"]["valid"] == 1
    assert result["candidate_denominator"]["failed"] == 1

    cross = finite_matrix_dual_dictionary()[0]
    boundary = _moment_sequence("1/160")
    exact_zero = verify_matrix_rational_dual(
        boundary, x_interval=["49/100", "51/100"], q_upper_by_kernel=["0", "0", "0"],
        z_b=cross["z_b"], z_c=cross["z_c"], lambdas=cross["lambdas"],
    )
    assert exact_zero["max_phi_upper_exact"] == "0/1"
    assert exact_zero["status"] == "UNRESOLVED_REGION_RETAINED"


def test_candidate_cap_retains_full_cell_and_malformed_dual_abstains():
    capped = propose_matrix_rational_dual_exclusion(
        _moment_sequence(), x_interval=["7/10", "4/5"], q_upper_by_kernel=["0", "0", "0"],
        max_candidates=1,
    )
    assert capped["status"] == "UNRESOLVED_REGION_RETAINED"
    denominator = capped["candidate_denominator"]
    assert denominator["planned"] == 2
    assert denominator["evaluated"] == denominator["valid"] == 1
    assert denominator["abstained"] == denominator["budget_stop"] == 1

    candidate = finite_matrix_dual_dictionary()[0]
    bad_dual = [row[:] for row in candidate["z_c"]]
    bad_dual[0][0] = "-1"
    abstain = verify_matrix_rational_dual(
        _moment_sequence("1/10"), x_interval=["49/100", "51/100"],
        q_upper_by_kernel=["0", "0", "0"], z_b=candidate["z_b"],
        z_c=bad_dual, lambdas=candidate["lambdas"],
    )
    assert abstain["status"] == "ABSTAIN_MATRIX_DUAL_INPUT"
    assert abstain["certified_exclusion"] is False

    nonsymmetric = [row[:] for row in candidate["z_c"]]
    nonsymmetric[0][3] = "1"
    malformed = verify_matrix_rational_dual(
        _moment_sequence("1/10"), x_interval=["49/100", "51/100"],
        q_upper_by_kernel=["0", "0", "0"], z_b=candidate["z_b"],
        z_c=nonsymmetric, lambdas=candidate["lambdas"],
    )
    assert malformed["status"] == "ABSTAIN_MATRIX_DUAL_INPUT"
    assert "real symmetric" in malformed["reasons"][0]


def test_diagnostic_artifacts_hashes_and_denominators(tmp_path):
    output = tmp_path / "matrix-dual"
    summary = run(output)
    assert summary["cases"]["cross_channel"]["status"] == "CERTIFIED_EXCLUSION"
    assert summary["cases"]["q_multiplier"]["status"] == "CERTIFIED_EXCLUSION"
    assert summary["cases"]["positive_node"]["status"] == "UNRESOLVED_REGION_RETAINED"
    denominator = summary["aggregate_candidate_denominator"]
    assert denominator["planned"] == denominator["valid"] + denominator["failed"] + denominator["abstained"]
    assert denominator == {
        "planned": 5104, "valid": 254, "failed": 1026, "abstained": 3824,
        "evaluated": 1280, "early_certificate_stop": 2549, "budget_stop": 1275,
    }
    assert summary["classification"] == "SYNTHETIC_EXACT_REAL_RATIONAL_EXPANDED_GRAM_SEARCH_ONLY"
    assert (output / "matrix_dual_outcomes.png").is_file()

    artifact_hashes = json.loads((output / "artifact_hashes.json").read_text())
    for name, expected in artifact_hashes["artifacts"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    source_hashes = json.loads((output / "source_hashes.json").read_text())
    for name, expected in source_hashes.items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected


def test_fraction_is_exact_and_float_inputs_are_rejected():
    candidate = finite_matrix_dual_dictionary()[0]
    result = verify_matrix_rational_dual(
        _moment_sequence("1/10"), x_interval=["49/100", "51/100"],
        q_upper_by_kernel=["0", "0", "0"], z_b=candidate["z_b"],
        z_c=candidate["z_c"], lambdas=candidate["lambdas"],
    )
    assert Fraction(result["max_phi_upper_exact"]) == Fraction(-3, 16)
    float_input = verify_matrix_rational_dual(
        _moment_sequence("1/10"), x_interval=[0.49, "51/100"],
        q_upper_by_kernel=["0", "0", "0"], z_b=candidate["z_b"],
        z_c=candidate["z_c"], lambdas=candidate["lambdas"],
    )
    assert float_input["status"] == "ABSTAIN_MATRIX_DUAL_INPUT"


def test_expanded_integer_gram_dictionary_is_finite_unique_and_reproducible():
    directions = _integer_directions(max_support=3)
    candidates = finite_matrix_dual_dictionary("expanded")
    assert len(directions) == 116
    assert len(candidates) == 1276
    signatures = {
        (tuple(tuple(row) for row in item["z_b"]),
         tuple(tuple(row) for row in item["z_c"]), tuple(item["lambdas"]))
        for item in candidates
    }
    assert len(signatures) == len(candidates)
    assert all(sum(value != 0 for value in vector) <= 3 for vector in directions)
    assert all(value in (-1, 0, 1) for vector in directions for value in vector)
    assert finite_matrix_dual_dictionary("expanded") == candidates


def test_expanded_dictionary_finds_known_certificates_and_retains_positive_node():
    cross = propose_matrix_rational_dual_exclusion(
        _moment_sequence("1/10"), x_interval=["49/100", "51/100"],
        q_upper_by_kernel=["0", "0", "0"], dictionary_profile="expanded",
    )
    assert cross["status"] == "CERTIFIED_EXCLUSION"
    assert cross["candidate_denominator"]["planned"] == 1276
    assert cross["candidate_profile"] == "expanded"

    q_bound = propose_matrix_rational_dual_exclusion(
        _moment_sequence(), x_interval=["7/10", "4/5"],
        q_upper_by_kernel=["0", "0", "0"], dictionary_profile="expanded",
    )
    assert q_bound["status"] == "CERTIFIED_EXCLUSION"
    assert q_bound["certificate"]["candidate_id"] == "kernel1_q_multiplier"

    retained = propose_matrix_rational_dual_exclusion(
        _moment_sequence(), x_interval=["9/20", "11/20"],
        q_upper_by_kernel=["0", "0", "0"], dictionary_profile="expanded",
    )
    denominator = retained["candidate_denominator"]
    assert retained["status"] == "UNRESOLVED_REGION_RETAINED"
    assert retained["best_admissible_phi_upper_exact"] == "1/80"
    assert denominator == {
        "planned": 1276, "valid": 250, "failed": 1026, "abstained": 0,
        "evaluated": 1276, "early_certificate_stop": 0, "budget_stop": 0,
    }


def test_expanded_candidate_cap_and_bad_profile_fail_closed():
    capped = propose_matrix_rational_dual_exclusion(
        _moment_sequence(), x_interval=["7/10", "4/5"],
        q_upper_by_kernel=["0", "0", "0"], max_candidates=1,
        dictionary_profile="expanded",
    )
    assert capped["status"] == "UNRESOLVED_REGION_RETAINED"
    assert capped["candidate_denominator"]["planned"] == 1276
    assert capped["candidate_denominator"]["budget_stop"] == 1275
    assert capped["candidate_denominator"]["abstained"] == 1275

    invalid = propose_matrix_rational_dual_exclusion(
        _moment_sequence(), x_interval=["7/10", "4/5"],
        q_upper_by_kernel=["0", "0", "0"], dictionary_profile="unbounded",
    )
    assert invalid["status"] == "ABSTAIN_MATRIX_PROPOSER_PROFILE"
    assert invalid["certified_exclusion"] is False
