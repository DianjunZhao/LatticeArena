from tasks.wilson_loop.f_lane_rational_dual_certificate import (
    run_diagnostic,
    verify_rational_dual_exclusion,
)


def test_exact_psd_witness_excludes_the_entire_incompatible_moment_node_box():
    result = verify_rational_dual_exclusion(
        [["1/2", "3/5"], ["1/10", "1/5"], ["0", "1/10"]],
        x_interval=["1/10", "1/5"],
        q_upper_at_t5="1",
        z_b=[["0", "0"], ["0", "0"]],
        z_c=[["1", "0"], ["0", "0"]],
    )

    assert result["status"] == "CERTIFIED_EXCLUSION"
    assert result["certified_exclusion"] is True
    assert result["max_pairing_upper_exact"] == "-3/10"
    assert result["moment_box_vertices_checked"] == 8
    assert result["denominators"] == {
        "planned": 1, "valid": 1, "failed": 0, "abstained": 0,
    }


def test_positive_ground_node_is_not_excluded_by_a_nonnegative_dual_pairing():
    result = verify_rational_dual_exclusion(
        [["1/5", "1/5"], ["1/25", "1/25"], ["1/125", "1/125"]],
        x_interval=["1/5", "1/5"],
        q_upper_at_t5="1/2",
        z_b=[["1", "0"], ["0", "1"]],
        z_c=[["0", "0"], ["0", "0"]],
    )

    assert result["status"] == "UNRESOLVED_REGION_RETAINED"
    assert result["certified_exclusion"] is False
    assert result["max_pairing_upper_exact"] == "26/375"
    assert result["denominators"]["abstained"] == 1


def test_exact_quadratic_maximum_checks_an_interior_stationary_point():
    result = verify_rational_dual_exclusion(
        [["1", "1"], ["1", "1"], ["1", "1"]],
        x_interval=["1/4", "3/4"],
        q_upper_at_t5="0",
        z_b=[["0", "0"], ["0", "1"]],
        z_c=[["1", "0"], ["0", "0"]],
    )

    assert result["status"] == "UNRESOLVED_REGION_RETAINED"
    assert result["max_pairing_upper_exact"] == "1/4"


def test_non_psd_asymmetric_and_float_witnesses_are_rejected():
    base = {
        "moment_box": [["1/2", "3/5"], ["1/10", "1/5"], ["0", "1/10"]],
        "x_interval": ["1/10", "1/5"],
        "q_upper_at_t5": "1",
        "z_b": [["0", "0"], ["0", "0"]],
        "z_c": [["1", "0"], ["0", "0"]],
    }
    for field, bad_value in (
        ("z_c", [["-1", "0"], ["0", "0"]]),
        ("z_c", [["1", "1"], ["0", "1"]]),
        ("z_c", [[1.0, 0], [0, 0]]),
    ):
        args = dict(base)
        args[field] = bad_value
        result = verify_rational_dual_exclusion(
            args.pop("moment_box"), **args,
        )
        assert result["status"] == "ABSTAIN_DUAL_CERTIFICATE_INPUT"
        assert result["certified_exclusion"] is False


def test_regression_report_keeps_unresolved_boxes_and_rejects_bad_witness():
    report = run_diagnostic()

    assert report["scenario_denominators"] == {
        "unit": "synthetic rational certificate scenario",
        "planned": 4, "valid": 3, "failed": 0, "abstained": 1,
    }
    assert report["certified_exclusions"] == 1
    assert report["unresolved_regions_retained"] == 2
    assert len(report["source_sha256"]) == 64
    assert report["physical_score"] is None
