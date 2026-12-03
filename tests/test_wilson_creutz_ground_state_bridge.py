from __future__ import annotations

import itertools
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import pytest

from tasks.wilson_loop.creutz_ground_state_bridge import (
    creutz_ground_state_log_residual_bound,
    exact_ellipsoid_creutz_stencil_extrema,
    exact_ellipsoid_polytope_creutz_stencil_extrema,
    exact_joint_creutz_stencil_extrema,
    refine_ellipsoid_polytope_creutz_stencil_extrema,
)
from tasks.wilson_loop.creutz_ellipsoid_support_diagnostic import run as run_ellipsoid_diagnostic
from tasks.wilson_loop.creutz_ellipsoid_polytope_diagnostic import (
    run as run_ellipsoid_polytope_diagnostic,
)
from tasks.wilson_loop.creutz_ellipsoid_polytope_adaptive_diagnostic import (
    run as run_adaptive_ellipsoid_polytope_diagnostic,
)


def _creutz(w: dict[tuple[int, int], float], r: int, t: int) -> float:
    return (math.log(w[r + 1, t]) - math.log(w[r + 1, t + 1])
            - math.log(w[r, t]) + math.log(w[r, t + 1]))


def test_all_four_cell_endpoint_residuals_fit_log_envelope() -> None:
    r, t = 2, 5
    energies = {r: 0.41, r + 1: 0.66}
    amplitudes = {r: 0.83, r + 1: 1.24}
    epsilons = [0.02, 0.05, 0.03, 0.01]
    result = creutz_ground_state_log_residual_bound(
        epsilons, reference_force_lower=0.20,
    )
    assert result["status"] == "CONDITIONAL_NOT_CERTIFIED"
    assert result["corner_order"] == ["Rplus_T", "Rplus_Tplus1", "R_T", "R_Tplus1"]
    assert result["physical_score"] is None
    assert result["relative_force_bias_bound"] == pytest.approx(
        result["absolute_force_bias_bound"] / 0.20
    )

    observed_biases = []
    signed_interval = result["signed_force_bias_interval"]
    for signs in itertools.product((-1.0, 1.0), repeat=4):
        residual = dict(zip(result["corner_order"],
                            (sign * eps for sign, eps in zip(signs, epsilons))))
        loops = {}
        for radius in (r, r + 1):
            for time in (t, t + 1):
                key = ("Rplus_" if radius == r + 1 else "R_") + (
                    "Tplus1" if time == t + 1 else "T"
                )
                loops[radius, time] = (
                    amplitudes[radius] * math.exp(-energies[radius] * time)
                    * (1.0 + residual[key])
                )
        truth = energies[r + 1] - energies[r]
        bias = _creutz(loops, r, t) - truth
        observed_biases.append(abs(bias))
        assert abs(bias) <= result["absolute_force_bias_bound"] + 2e-14
        assert signed_interval[0] - 2e-14 <= bias <= signed_interval[1] + 2e-14
    assert max(observed_biases) <= result["absolute_force_bias_bound"] + 2e-14
    assert (result["signed_force_absolute_bias_bound"]
            <= result["symmetric_force_bias_bound_outward"])
    zero = creutz_ground_state_log_residual_bound([0.0] * 4)
    assert zero["signed_force_bias_interval"] == [0.0, 0.0]
    assert zero["symmetric_force_bias_bound_outward"] == 0.0
    assert result["signed_relative_force_absolute_bias_bound"] == pytest.approx(
        result["signed_force_absolute_bias_bound"] / 0.20,
    )
    assert result["signed_relative_force_bias_interval"][0] <= 0.0
    assert result["signed_relative_force_bias_interval"][1] >= 0.0
    assert result["signed_relative_force_bias_interval_at_reference_lower"] == pytest.approx(
        [value / 0.20 for value in signed_interval],
    )
    assert (result["signed_relative_force_absolute_bias_bound"]
            <= result["symmetric_relative_force_bias_bound_outward"])


@pytest.mark.parametrize("bad", [-1e-6, 1.0, math.inf, math.nan, True])
def test_relative_error_domain_fails_closed(bad: float) -> None:
    with pytest.raises((TypeError, ValueError)):
        creutz_ground_state_log_residual_bound([0.01, bad, 0.01, 0.01])


def test_near_unit_error_remains_finite_but_nonpositive_reference_is_rejected() -> None:
    near_one = math.nextafter(1.0, 0.0)
    result = creutz_ground_state_log_residual_bound([near_one, 0.0, 0.0, 0.0])
    assert math.isfinite(result["absolute_force_bias_bound"])
    assert result["absolute_force_bias_bound"] >= -math.log1p(-near_one)
    assert result["absolute_force_bias_bound"] - -math.log1p(-near_one) < 1e-12
    assert len(result["signed_force_bias_interval"]) == 2
    assert (result["signed_force_absolute_bias_bound"]
            <= result["symmetric_force_bias_bound_outward"])
    with pytest.raises(ValueError, match="reference_force_lower"):
        creutz_ground_state_log_residual_bound([0.01] * 4, reference_force_lower=0.0)
    with pytest.raises(ValueError, match="four signed-log cells"):
        creutz_ground_state_log_residual_bound([0.01] * 3)


def _slab(coefficients, lower, upper):
    return {"coefficients": coefficients, "lower": lower, "upper": upper}


def _exact_interval(result):
    return [
        Fraction(item["numerator"], item["denominator"])
        for item in result["exact_interval"]
    ]


def test_joint_lp_tightens_diagonal_slice_with_no_box_corner_witness() -> None:
    result = exact_joint_creutz_stencil_extrema(
        [[0, 1]] * 4,
        constraints=[_slab([1, 1, 1, 1], "1/2", "1/2")],
    )
    assert result["status"] == "CONDITIONAL_NOT_CERTIFIED"
    assert result["physical_score"] is None
    assert _exact_interval(result) == [Fraction(-1, 2), Fraction(1, 2)]
    for witness in (result["minimum_witness_exact"], result["maximum_witness_exact"]):
        assert sum(Fraction(value) for value in witness) == Fraction(1, 2)
    # A sum of 1/2 cannot occur at any vertex of the original [0,1]^4 box.
    assert result["feasible_vertex_count"] > 0


def test_joint_lp_handles_implicit_face_equalities_and_singleton() -> None:
    implicit_face = exact_joint_creutz_stencil_extrema(
        [[0, 1]] * 4,
        constraints=[_slab([1, 1, 1, 0], -1, 0)],
    )
    assert _exact_interval(implicit_face) == [Fraction(0), Fraction(1)]
    assert all(Fraction(value) == 0 for value in implicit_face["minimum_witness_exact"][:3])

    paired_equalities = exact_joint_creutz_stencil_extrema(
        [[0, 1]] * 4,
        constraints=[
            _slab([1, -1, 0, 0], 0, 0),
            _slab([0, 0, 1, -1], 0, 0),
        ],
    )
    assert _exact_interval(paired_equalities) == [Fraction(0), Fraction(0)]

    singleton = exact_joint_creutz_stencil_extrema(
        [[1, 1], [0, 0], [0, 0], [0, 0]],
    )
    assert _exact_interval(singleton) == [Fraction(1), Fraction(1)]
    assert singleton["minimum_witness_exact"] == ["1", "0", "0", "0"]


def test_joint_lp_uses_exact_rationals_for_near_singular_active_rows() -> None:
    tiny = Fraction(1, 1 << 80)
    rhs = Fraction(3, 1 << 82)
    result = exact_joint_creutz_stencil_extrema(
        [[0, 1]] * 4,
        constraints=[
            _slab([1, 0, 0, 0], 0, 0),
            _slab([1, tiny, 0, 0], rhs, rhs),
            _slab([0, 0, 1, 0], 0, 0),
            _slab([0, 0, 0, 1], 0, 0),
        ],
    )
    assert _exact_interval(result) == [Fraction(-3, 4), Fraction(-3, 4)]


def test_joint_lp_empty_set_zero_rows_and_outward_third() -> None:
    empty = exact_joint_creutz_stencil_extrema(
        [[0, 1]] * 4,
        constraints=[_slab([1, 0, 0, 0], math.nextafter(1.0, math.inf),
                           math.nextafter(1.0, math.inf))],
    )
    assert empty["status"] == "ABSTAIN_EMPTY_JOINT_LOG_RESIDUAL_SET"
    assert empty["exact_interval"] is None
    assert empty["physical_score"] is None

    same_box = exact_joint_creutz_stencil_extrema(
        [[0, 1]] * 4, constraints=[_slab([0, 0, 0, 0], -1, 1)],
    )
    assert _exact_interval(same_box) == [Fraction(-2), Fraction(2)]
    at_slab_limit = exact_joint_creutz_stencil_extrema(
        [[0, 1]] * 4,
        constraints=[_slab([0, 0, 0, 0], -1, 1)] * 8,
    )
    assert _exact_interval(at_slab_limit) == [Fraction(-2), Fraction(2)]
    assert at_slab_limit["basis_combinations_examined"] == math.comb(24, 4)
    zero_row_conflict = exact_joint_creutz_stencil_extrema(
        [[0, 1]] * 4, constraints=[_slab([0, 0, 0, 0], 1, 2)],
    )
    assert zero_row_conflict["status"] == "ABSTAIN_EMPTY_JOINT_LOG_RESIDUAL_SET"

    third = exact_joint_creutz_stencil_extrema(
        [["1/3", "1/3"], [0, 0], [0, 0], [0, 0]],
    )
    exact = _exact_interval(third)
    low, high = third["outward_float_interval"]
    assert exact == [Fraction(1, 3), Fraction(1, 3)]
    assert Fraction.from_float(low) <= exact[0] <= exact[1] <= Fraction.from_float(high)

    outside_float = exact_joint_creutz_stencil_extrema(
        [[10**400, 10**400], [0, 0], [0, 0], [0, 0]],
    )
    assert _exact_interval(outside_float) == [Fraction(10**400), Fraction(10**400)]
    assert outside_float["outward_float_interval"] is None
    assert outside_float["float_output_status"] == "EXACT_RATIONAL_ONLY_OUTSIDE_FINITE_BINARY64"


def test_joint_lp_validation_and_bridge_integration_keep_conditional_status() -> None:
    for bad_box in ([[0, 1]] * 3, [[1, 0]] + [[0, 1]] * 3):
        with pytest.raises(ValueError):
            exact_joint_creutz_stencil_extrema(bad_box)
    with pytest.raises(ValueError, match="four entries"):
        exact_joint_creutz_stencil_extrema(
            [[0, 1]] * 4,
            constraints=[_slab([1, 0, 0], 0, 1)],
        )
    with pytest.raises(ValueError, match="at most eight"):
        exact_joint_creutz_stencil_extrema(
            [[0, 1]] * 4,
            constraints=[_slab([0, 0, 0, 0], -1, 1)] * 9,
        )
    with pytest.raises(ValueError):
        exact_joint_creutz_stencil_extrema(
            [[0, 1]] * 4, constraints=[_slab([0, 0, 0, 0], math.nan, 1)],
        )

    bridged = creutz_ground_state_log_residual_bound(
        [0.02] * 4,
        reference_force_lower=0.25,
        joint_delta_constraints=[
            _slab([1, 0, 0, 0], "0.01", "0.01"),
            _slab([0, 1, 0, 0], 0, 0),
            _slab([0, 0, 1, 0], 0, 0),
            _slab([0, 0, 0, 1], 0, 0),
        ],
    )
    assert bridged["status"] == "CONDITIONAL_NOT_CERTIFIED"
    assert bridged["physical_score"] is None
    assert bridged["joint_signed_stencil_extrema"]["status"] == "CONDITIONAL_NOT_CERTIFIED"
    relative = bridged["joint_signed_relative_force_bias"]
    assert relative["interval_at_reference_lower_outward"][0] > 0
    assert relative["all_reference_forces_ge_lower_outward"][0] == 0.0
    assert relative["all_reference_forces_ge_lower_outward"][1] > 0

    marginal = creutz_ground_state_log_residual_bound([0.02] * 4)
    outward_fringe = marginal["per_corner_signed_log_residual_intervals"][0][1]
    fringe_only = creutz_ground_state_log_residual_bound(
        [0.02] * 4,
        joint_delta_constraints=[_slab([1, 0, 0, 0], outward_fringe, outward_fringe)],
    )
    assert fringe_only["status"] == "CONDITIONAL_NOT_CERTIFIED"
    assert fringe_only["signed_force_bias_interval"] is not None
    assert (fringe_only["joint_signed_stencil_extrema"]["status"]
            == "ABSTAIN_JOINT_FEASIBILITY_NOT_ESTABLISHED")
    assert fringe_only["joint_signed_stencil_extrema"]["outer_candidate_exact_interval"] is not None


def test_exact_ellipsoid_support_handles_isotropic_and_singular_shapes() -> None:
    isotropic = [[Fraction(1, 10_000) if i == j else 0 for j in range(4)]
                 for i in range(4)]
    result = exact_ellipsoid_creutz_stencil_extrema([0] * 4, isotropic)
    assert result["status"] == "CONDITIONAL_NOT_CERTIFIED"
    assert result["positive_semidefinite_exact"] is True
    assert result["principal_minor_count"] == 15
    low, high = map(Fraction, result["ellipsoid_outer_interval_exact"])
    assert low <= Fraction(-1, 50) <= Fraction(1, 50) <= high
    assert Fraction(-1, 50) - low < Fraction(1, 2**180)
    assert high - Fraction(1, 50) < Fraction(1, 2**180)
    assert result["coverage_status"] == "NOT_ASSESSED"
    assert result["physical_score"] is None

    # A rank-one common-mode error is orthogonal to (+,-,-,+), so its
    # conditional objective support is exactly zero despite nonzero residuals.
    rank_one = [[Fraction(1, 400) for _ in range(4)] for _ in range(4)]
    common_mode = exact_ellipsoid_creutz_stencil_extrema([0] * 4, rank_one)
    assert common_mode["support_radius_squared_exact"] == "0"
    assert common_mode["ellipsoid_outer_interval_exact"] == ["0", "0"]


def test_ellipsoid_support_intersects_marginal_and_fails_closed() -> None:
    diagonal = [[Fraction(1, 10_000) if i == j else 0 for j in range(4)]
                for i in range(4)]
    bridged = creutz_ground_state_log_residual_bound(
        [0.02] * 4,
        reference_force_lower=0.2,
        joint_delta_ellipsoid={"center": [0] * 4, "shape_matrix": diagonal},
    )
    ellipsoid = bridged["ellipsoid_signed_stencil_extrema"]
    assert ellipsoid["status"] == "CONDITIONAL_NOT_CERTIFIED"
    assert ellipsoid["intersection_count"] == 1
    assert ellipsoid["intersection_feasibility_checked"] is False
    assert ellipsoid["intersected_outer_interval_float"] is not None
    assert bridged["ellipsoid_signed_relative_force_bias"][
        "all_reference_forces_ge_lower_outward"][0] <= 0.0

    disjoint = exact_ellipsoid_creutz_stencil_extrema(
        [1, 0, 0, 0], [[0] * 4 for _ in range(4)],
        intersect_intervals=[[-0.1, 0.1]],
    )
    assert disjoint["status"] == "ABSTAIN_DISJOINT_OBJECTIVE_OUTERS"
    assert disjoint["intersected_outer_interval_exact"] is None

    with pytest.raises(ValueError, match="positive semidefinite"):
        exact_ellipsoid_creutz_stencil_extrema(
            [0] * 4,
            [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
        )
    with pytest.raises(ValueError, match="exactly symmetric"):
        exact_ellipsoid_creutz_stencil_extrema(
            [0] * 4,
            [[1, 1, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
        )


def test_ellipsoid_polytope_support_cuts_tighten_and_verify_witness() -> None:
    shape = [[Fraction(1, 10_000) if i == j else 0 for j in range(4)]
             for i in range(4)]
    common = [Fraction(1)] * 4
    objective = [Fraction(1), Fraction(-1), Fraction(-1), Fraction(1)]
    constraints = [{
        "coefficients": common,
        "lower": Fraction(3, 200),
        "upper": Fraction(3, 200),
    }]
    directions = [
        objective,
        [common[i] + objective[i] for i in range(4)],
        [common[i] - objective[i] for i in range(4)],
    ]
    box = [[Fraction(-3, 100), Fraction(3, 100)] for _ in range(4)]
    witness = [Fraction(3, 800)] * 4
    result = exact_ellipsoid_polytope_creutz_stencil_extrema(
        [0] * 4, shape, box, constraints=constraints,
        support_directions=directions, feasibility_witness=witness,
    )
    lower, upper = map(float, result["outward_float_interval"])
    assert result["status"] == "CONDITIONAL_OUTER_BOUND"
    assert result["feasibility_status"] == "WITNESS_VERIFIED"
    assert result["common_feasibility_witness"][
        "ellipsoid_quadratic_form_exact"] == "9/16"
    assert result["halfspace_count"] == 16
    assert result["basis_combinations_examined"] == 1820
    assert lower < -0.01328 and upper > 0.01328
    assert abs(lower) < 0.01329 and abs(upper) < 0.01329
    assert result["physical_score"] is None

    bridged = creutz_ground_state_log_residual_bound(
        [0.03] * 4,
        joint_delta_ellipsoid={"center": [0] * 4, "shape_matrix": shape},
        joint_delta_ellipsoid_intersection={
            "delta_intervals": box,
            "constraints": constraints,
            "support_directions": directions,
            "feasibility_witness": witness,
            "adaptive_refinement": {
                "max_rounds": 2,
                "gap_tolerance": "1/1000000",
                "line_search_bits": 64,
            },
        },
    )
    ellipsoid = bridged["ellipsoid_signed_stencil_extrema"]
    assert ellipsoid["status"] == "CONDITIONAL_NOT_CERTIFIED"
    assert ellipsoid["intersection_feasibility_checked"] is True
    assert ellipsoid["delta_polytope_outer"]["feasibility_status"] == "WITNESS_VERIFIED"
    assert ellipsoid["delta_polytope_outer"]["adaptive_refinement"]["status"] \
        == "TOLERANCE_MET"
    assert ellipsoid["intersected_outer_interval_float"][1] <= upper


def test_adaptive_ellipsoid_refinement_tightens_positive_definite_fixture() -> None:
    shape = [[Fraction(1, 10_000) if i == j else 0 for j in range(4)]
             for i in range(4)]
    common = [Fraction(1)] * 4
    objective = [Fraction(1), Fraction(-1), Fraction(-1), Fraction(1)]
    constraints = [{
        "coefficients": common,
        "lower": Fraction(3, 200),
        "upper": Fraction(3, 200),
    }]
    initial_directions = [
        objective,
        [common[i] + objective[i] for i in range(4)],
        [common[i] - objective[i] for i in range(4)],
    ]
    result = refine_ellipsoid_polytope_creutz_stencil_extrema(
        [0] * 4, shape,
        [[Fraction(-3, 100), Fraction(3, 100)] for _ in range(4)],
        constraints=constraints,
        support_directions=initial_directions,
        feasibility_witness=[Fraction(3, 800)] * 4,
        max_rounds=5,
        gap_tolerance="1/100000000",
    )
    adaptive = result["adaptive_refinement"]
    assert adaptive["status"] == "TOLERANCE_MET"
    assert adaptive["tolerance_met"] is True
    assert adaptive["support_direction_count_initial"] == 3
    assert adaptive["support_direction_count_final"] == 7
    assert adaptive["rounds_used"] == 3
    assert result["basis_combinations_examined"] == 10_626
    assert result["physical_score"] is None
    exact_lower, exact_upper = map(Fraction, result["exact_interval_text"])
    analytic_radius_squared = Fraction(7, 40_000)
    assert exact_lower < 0 < exact_upper
    assert exact_lower * exact_lower >= analytic_radius_squared
    assert exact_upper * exact_upper >= analytic_radius_squared
    gap_trace = [
        max(Fraction(row["lower_gap_exact"]), Fraction(row["upper_gap_exact"]))
        for row in adaptive["rounds"]
    ]
    assert all(left > right for left, right in zip(gap_trace, gap_trace[1:]))
    assert all(
        Fraction(cut["normalized_separation_distance_squared_exact"]) > 0
        for cut in adaptive["generated_separators"]
    )
    assert "minimum_outer_face_witnesses_exact" not in result


def test_adaptive_ellipsoid_refinement_handles_rank_deficient_range() -> None:
    shape = [[Fraction(1, 400) for _ in range(4)] for _ in range(4)]
    zero = [Fraction(0)] * 4
    result = refine_ellipsoid_polytope_creutz_stencil_extrema(
        zero, shape, [[-1, 1] for _ in range(4)],
        support_directions=[[1, 0, 0, 0]],
        feasibility_witness=zero,
        max_rounds=5,
        gap_tolerance="0",
    )
    adaptive = result["adaptive_refinement"]
    assert adaptive["status"] == "TOLERANCE_MET"
    assert result["exact_interval_text"] == ["0", "0"]
    assert adaptive["support_direction_count_final"] == 4
    assert {cut["separation_kind"] for cut in adaptive["generated_separators"]} \
        == {"outside_ellipsoid_range"}
    assert result["physical_score"] is None


def test_adaptive_ellipsoid_refinement_without_witness_and_at_round_budget() -> None:
    rank_one = [[Fraction(1, 400) for _ in range(4)] for _ in range(4)]
    zero = [Fraction(0)] * 4
    box = [[-1, 1] for _ in range(4)]
    initial = [[1, 0, 0, 0]]
    capped = refine_ellipsoid_polytope_creutz_stencil_extrema(
        zero, rank_one, box,
        support_directions=initial,
        max_rounds=0,
        gap_tolerance="0",
    )
    baseline = exact_ellipsoid_polytope_creutz_stencil_extrema(
        zero, rank_one, box, support_directions=initial,
    )
    assert capped["adaptive_refinement"]["status"] == "ROUND_BUDGET_EXHAUSTED"
    assert capped["adaptive_refinement"]["rounds_used"] == 1
    assert capped["exact_interval_text"] == baseline["exact_interval_text"]
    assert capped["adaptive_refinement"]["lower_gap_exact"] is None
    assert capped["adaptive_refinement"]["upper_gap_exact"] is None

    no_witness = refine_ellipsoid_polytope_creutz_stencil_extrema(
        zero, rank_one, box,
        support_directions=initial,
        max_rounds=5,
        gap_tolerance="0",
    )
    assert no_witness["adaptive_refinement"]["status"] == "TOLERANCE_MET"
    assert no_witness["exact_interval_text"] == ["0", "0"]
    assert no_witness["common_feasibility_witness"] is None
    assert no_witness["feasibility_status"] == "NOT_CHECKED"
    assert no_witness["adaptive_refinement"]["lower_gap_exact"] == "0"
    assert no_witness["adaptive_refinement"]["upper_gap_exact"] == "0"


def test_ellipsoid_polytope_abstains_on_empty_outer_and_bad_witness() -> None:
    shape = [[Fraction(1, 10_000) if i == j else 0 for j in range(4)]
             for i in range(4)]
    common = [Fraction(1)] * 4
    impossible = exact_ellipsoid_polytope_creutz_stencil_extrema(
        [0] * 4, shape, [[-1, 1] for _ in range(4)],
        constraints=[{"coefficients": common, "lower": 1, "upper": 1}],
        support_directions=[common],
    )
    assert impossible["status"] == "ABSTAIN_EMPTY_OUTER_POLYTOPE"
    assert impossible["exact_interval"] is None

    with pytest.raises(ValueError, match="outside the ellipsoid"):
        exact_ellipsoid_polytope_creutz_stencil_extrema(
            [0] * 4, shape, [[-1, 1] for _ in range(4)],
            feasibility_witness=[1, 0, 0, 0],
        )
    rank_one = [[Fraction(1, 400) for _ in range(4)] for _ in range(4)]
    with pytest.raises(ValueError, match="outside the ellipsoid range"):
        exact_ellipsoid_polytope_creutz_stencil_extrema(
            [0] * 4, rank_one, [[-1, 1] for _ in range(4)],
            feasibility_witness=[1, 0, 0, 0],
        )
    with pytest.raises(ValueError, match="certified inward log box"):
        creutz_ground_state_log_residual_bound(
            [0.001] * 4,
            joint_delta_ellipsoid={
                "center": [0] * 4,
                "shape_matrix": [[1 if i == j else 0 for j in range(4)]
                                 for i in range(4)],
            },
            joint_delta_ellipsoid_intersection={
                "delta_intervals": [[-1, 1] for _ in range(4)],
                "feasibility_witness": [Fraction(1, 2), 0, 0, 0],
            },
        )


def test_ellipsoid_diagnostic_writes_hashed_text_and_figure(tmp_path: Path) -> None:
    output = tmp_path / "ellipsoid"
    summary = run_ellipsoid_diagnostic(output)
    saved = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    assert summary["status"] == saved["status"] == "CONDITIONAL_NOT_CERTIFIED"
    assert saved["physical_score"] is None
    assert saved["incompatible_result"]["status"] == "ABSTAIN_DISJOINT_OBJECTIVE_OUTERS"
    assert (output / "ellipsoid_support.png").stat().st_size > 5_000
    for name, digest in json.loads(
        (output / "artifact_hashes.json").read_text(encoding="utf-8")
    ).items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest


def test_ellipsoid_polytope_diagnostic_writes_hashed_text_and_figure(
    tmp_path: Path,
) -> None:
    output = tmp_path / "ellipsoid-polytope"
    summary = run_ellipsoid_polytope_diagnostic(output)
    saved = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    assert summary["status"] == saved["status"] == "CONDITIONAL_NOT_CERTIFIED"
    assert saved["uses_production_or_sealed_data"] is False
    assert saved["polytope_result"]["feasibility_status"] == "WITNESS_VERIFIED"
    assert saved["polytope_result"]["outward_float_interval"][1] < 0.014
    baseline = saved["polytope_result"]["outward_float_interval"]
    refined = saved["refined_polytope_result"]["outward_float_interval"]
    analytic = saved["analytic_reference"]["interval_float"]
    assert refined[0] <= analytic[0] <= analytic[1] <= refined[1]
    assert refined[1] < baseline[1]
    assert saved["support_direction_refinement"][
        "upper_endpoint_excess_tightening_factor"
    ] > 1_000
    assert saved["support_direction_refinement"]["refined_basis_combinations"] == 20_475
    assert (output / "ellipsoid_polytope_support.png").stat().st_size > 5_000
    for name, digest in json.loads(
        (output / "artifact_hashes.json").read_text(encoding="utf-8")
    ).items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest


def test_adaptive_ellipsoid_polytope_diagnostic_writes_hashed_text_and_figure(
    tmp_path: Path,
) -> None:
    output = tmp_path / "ellipsoid-polytope-adaptive"
    summary = run_adaptive_ellipsoid_polytope_diagnostic(output)
    saved = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    adaptive = saved["adaptive_result"]
    assert summary["status"] == saved["status"] == "CONDITIONAL_NOT_CERTIFIED"
    assert saved["uses_production_or_sealed_data"] is False
    assert saved["physical_score"] is None
    assert adaptive["adaptive_refinement"]["status"] == "TOLERANCE_MET"
    assert adaptive["adaptive_refinement"]["support_direction_count_final"] == 7
    assert adaptive["basis_combinations_examined"] == 10_626
    assert (output / "adaptive_support_refinement.png").stat().st_size > 5_000
    for name, digest in json.loads(
        (output / "artifact_hashes.json").read_text(encoding="utf-8")
    ).items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
