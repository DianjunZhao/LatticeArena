"""Synthetic coverage checks for periodic-mass F0 union-box outer bounds."""
import math
from decimal import Decimal, localcontext
from fractions import Fraction
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from tasks.optimize_gaussian.d06_reference_f0_robust import (
    reference_box_block_lower_envelopes,
    reference_box_shared_mean_envelopes,
    reference_union_robust_iut_decision,
)
from tasks.optimize_gaussian.d06_union_denominator_witness_diagnostic import run as run_witness_diagnostic
from tasks.optimize_gaussian.d06_reference_f0_union import (
    multiply_positive_scale_intervals_outward,
    periodic_pp_mass_subinterval_scale_box,
    union_box_reference_envelopes,
)
from tasks.optimize_gaussian.d06_reference_f0_union_diagnostic import run as build_diagnostic


TIMES = np.asarray([2, 3, 4, 5])
DISCREPANCY = np.tile([0.98, 1.02], (4, 1))
F0_HAT = np.asarray([
    math.exp(-0.2 * int(t)) + math.exp(-0.2 * (16 - int(t))) for t in TIMES
])


def _boxes(n):
    edges = np.linspace(0.1, 0.3, n + 1)
    return [periodic_pp_mass_subinterval_scale_box(
        [edges[i], edges[i + 1]], nt=16, times=TIMES,
        f0_hat=F0_HAT, discrepancy_multipliers=DISCREPANCY,
    ) for i in range(n)]


def _synthetic_q():
    rng = np.random.default_rng(313)
    return rng.uniform(0.65, 1.9, size=(6, 3, 4))


def test_pp_mass_subinterval_boxes_cover_dense_mass_profile_with_discrepancy():
    boxes = _boxes(8)
    for mass in np.linspace(0.1, 0.3, 401):
        index = min(int((mass - 0.1) / 0.2 * len(boxes)), len(boxes) - 1)
        true_shape = np.asarray([
            math.exp(-mass * int(t)) + math.exp(-mass * (16 - int(t)))
            for t in TIMES
        ]) / F0_HAT
        scale = true_shape * np.asarray([1.0, 0.98, 1.02, 1.0])
        assert np.all(scale >= boxes[index][:, 0])
        assert np.all(scale <= boxes[index][:, 1])


def test_pp_mass_subinterval_boxes_enclose_high_precision_decimal_profile():
    lower_mass, upper_mass = 0.1, 0.3
    reference = F0_HAT
    boxes = periodic_pp_mass_subinterval_scale_box(
        [lower_mass, upper_mass], nt=16, times=TIMES,
        f0_hat=reference, discrepancy_multipliers=DISCREPANCY,
    )

    def decimal_fraction(value):
        return Decimal(value.numerator) / Decimal(value.denominator)

    def profile(mass, time):
        return (-mass * time).exp() + (-mass * (16 - time)).exp()

    mass_points = [
        Fraction.from_float(lower_mass),
        (Fraction.from_float(lower_mass) + Fraction.from_float(upper_mass)) / 2,
        Fraction.from_float(upper_mass),
    ]
    with localcontext() as ctx:
        ctx.prec = 240
        for index, time in enumerate(TIMES):
            denominator = decimal_fraction(Fraction.from_float(float(reference[index])))
            for mass in mass_points:
                true_shape = profile(decimal_fraction(mass), int(time))
                for discrepancy in DISCREPANCY[index]:
                    exact_scale = (
                        true_shape / denominator
                        * decimal_fraction(Fraction.from_float(float(discrepancy)))
                    )
                    assert Decimal.from_float(boxes[index, 0]) <= exact_scale
                    assert Decimal.from_float(boxes[index, 1]) >= exact_scale


def test_pp_mass_subinterval_handles_subnormal_mass_and_fails_closed_on_overflow():
    smallest = float(np.nextafter(0.0, 1.0))
    tiny = periodic_pp_mass_subinterval_scale_box(
        [smallest, 2 * smallest], nt=4, times=[1], f0_hat=[2.0],
        discrepancy_multipliers=[[0.9, 1.1]],
    )
    assert 0.0 < tiny[0, 0] <= tiny[0, 1]
    assert tiny[0, 0] <= 0.9 <= 1.1 <= tiny[0, 1]

    with pytest.raises(ValueError, match="overflow"):
        periodic_pp_mass_subinterval_scale_box(
            [0.1, 0.2], nt=4, times=[1], f0_hat=[smallest],
            discrepancy_multipliers=[[1.0, 1e308]],
        )


def test_positive_scale_box_product_uses_exact_dyadic_outward_rounding():
    left = np.tile([0.91, 1.09], (4, 1))
    right = np.tile([0.97, 1.03], (4, 1))
    product = multiply_positive_scale_intervals_outward(left, right)
    lower_exact = Fraction.from_float(0.91) * Fraction.from_float(0.97)
    upper_exact = Fraction.from_float(1.09) * Fraction.from_float(1.03)
    assert Fraction.from_float(float(product[0, 0])) <= lower_exact
    assert Fraction.from_float(float(product[0, 1])) >= upper_exact

    largest = float(np.finfo(np.float64).max)
    with pytest.raises(ValueError, match="overflow"):
        multiply_positive_scale_intervals_outward(
            np.tile([largest, largest], (4, 1)),
            np.tile([largest, largest], (4, 1)),
        )


def test_union_envelope_is_minimum_of_box_envelopes_and_preserves_denominator():
    q = _synthetic_q()
    boxes = _boxes(4)
    actual = union_box_reference_envelopes(q, f0_scale_boxes=boxes)
    per_box_shared = [reference_box_shared_mean_envelopes(q, f0_scale_bounds=box)
                      for box in boxes]
    per_box_block = [reference_box_block_lower_envelopes(q, f0_scale_bounds=box)
                     for box in boxes]
    assert actual["box_count"] == 4
    for arm in ("same_budget_slsqp", "degree4_chebyshev"):
        assert actual["shared_reference_contrast_lower"][arm] == min(
            row["shared_reference_contrast_lower"][arm] for row in per_box_shared
        )
        np.testing.assert_allclose(
            actual["union_blockwise_contrast_lower"][arm],
            np.min(np.asarray([row["blockwise_contrast_lower"][arm]
                               for row in per_box_block]), axis=0),
            rtol=0.0, atol=0.0,
        )
    np.testing.assert_allclose(
        actual["union_blockwise_trainable_risk_lower"],
        np.min(np.asarray([row["blockwise_trainable_risk_lower"]
                           for row in per_box_block]), axis=0),
        rtol=0.0, atol=0.0,
    )
    assert actual["certified"] is False
    assert actual["physical_score"] is None


def test_mass_partition_union_is_no_more_conservative_than_its_hull_box():
    q = _synthetic_q()
    boxes = _boxes(8)
    hull = np.column_stack((
        np.min(np.asarray([box[:, 0] for box in boxes]), axis=0),
        np.max(np.asarray([box[:, 1] for box in boxes]), axis=0),
    ))
    union = union_box_reference_envelopes(q, f0_scale_boxes=boxes)
    coarse = reference_box_shared_mean_envelopes(q, f0_scale_bounds=hull)
    for arm in ("same_budget_slsqp", "degree4_chebyshev"):
        # The hull contains every segment box, so its infimum cannot be larger.
        assert (union["shared_reference_contrast_lower"][arm]
                >= coarse["shared_reference_contrast_lower"][arm] - 2e-15)


def test_nested_mass_partition_refinement_does_not_lower_envelope():
    q = _synthetic_q()
    results = [union_box_reference_envelopes(q, f0_scale_boxes=_boxes(n))
               for n in (1, 2, 4, 8)]
    for arm in ("same_budget_slsqp", "degree4_chebyshev"):
        lower = [row["shared_reference_contrast_lower"][arm] for row in results]
        assert lower == sorted(lower)


def test_union_iut_accepts_disjoint_witnesses_when_each_box_is_covered():
    n_blocks = 2000
    q = np.zeros((n_blocks, 3, 4), dtype=np.float64)
    q[:n_blocks // 2, 0, :] = [1.0, 2.0, 1.0, 2.0]
    q[n_blocks // 2:, 0, :] = [2.0, 1.0, 2.0, 1.0]
    boxes = [
        {"box_id": "crossed-a", "bounds_by_time": [[2.0, 2.0], [1.0, 1.0],
                                                       [2.0, 2.0], [1.0, 1.0]]},
        {"box_id": "crossed-b", "bounds_by_time": [[1.0, 1.0], [2.0, 2.0],
                                                       [1.0, 1.0], [2.0, 2.0]]},
    ]
    decision = reference_union_robust_iut_decision(
        q,
        f0_scale_boxes_by_id=boxes,
        block_ids=np.arange(10_000, 10_000 + n_blocks, dtype=np.int64),
        f0_confidence_set_receipt_sha256="a" * 64,
        reference_score_independence_receipt_sha256="b" * 64,
        numerical_error_receipt_sha256="c" * 64,
        alpha_reference=0.01,
        gamma_ps_lower=1.0,
        tv_bound_after_burn_in=0.0,
        burn_in_blocks=0,
        epsilon_num=0.0,
        alpha_total=0.05,
    )

    box_witnesses = [
        set(row["positive_denominator_witness"]["witness_block_ids"])
        for row in decision["boxwise_decisions"]
    ]
    assert box_witnesses[0] and box_witnesses[1]
    assert not box_witnesses[0].intersection(box_witnesses[1])
    assert decision["positive_denominator_witness"][
        "observed_for_every_reference_in_union"
    ] is True
    assert decision["positive_denominator_witness"][
        "witness_block_ids_by_box"
    ] == {
        "crossed-a": sorted(box_witnesses[0]),
        "crossed-b": sorted(box_witnesses[1]),
    }
    assert decision["positive_denominator_witness"][
        "common_witness_block_ids"
    ] == []
    assert decision["positive_denominator_witness"][
        "witness_identity_may_vary_by_box"
    ] is True
    assert decision["status"] == "CONDITIONAL_F0_ROBUST_IUT_PASS"
    assert all(row["pass"] for row in decision["contrast_tests"].values())
    json.dumps(decision, sort_keys=True, allow_nan=False)


def test_union_witness_figure_and_hashes(tmp_path):
    output = tmp_path / "boxwise-witness"
    summary = run_witness_diagnostic(output)
    assert summary["decision"]["status"] == "CONDITIONAL_F0_ROBUST_IUT_PASS"
    assert summary["decision"]["common_witness_block_ids"] == []
    assert summary["missing_box_negative_control"]["status"] == (
        "CONDITIONAL_F0_ROBUST_IUT_ABSTAIN"
    )
    assert (output / "boxwise_denominator_witnesses.png").is_file()
    artifacts = json.loads((output / "artifact_hashes.json").read_text())["artifacts"]
    for name, expected in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    sources = json.loads((output / "source_hashes.json").read_text())
    for name, expected in sources.items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected


def test_union_rejects_empty_or_malformed_mass_subintervals():
    with pytest.raises(ValueError, match="at least one"):
        union_box_reference_envelopes(_synthetic_q(), f0_scale_boxes=[])
    with pytest.raises(ValueError, match="0 < lower"):
        periodic_pp_mass_subinterval_scale_box(
            [0.0, 0.2], nt=16, times=TIMES, f0_hat=F0_HAT,
            discrepancy_multipliers=DISCREPANCY,
        )
    with pytest.raises(ValueError, match="ordered intervals"):
        periodic_pp_mass_subinterval_scale_box(
            [0.1, 0.2], nt=16, times=TIMES, f0_hat=F0_HAT,
            discrepancy_multipliers=np.tile([1.1, 1.0], (4, 1)),
        )


def test_outward_union_diagnostic_has_hashed_figure_and_arithmetic_contract(tmp_path):
    output = tmp_path / "f0-union-outward"
    summary = build_diagnostic(output)
    protocol = json.loads((output / "protocol.json").read_text())
    manifest = json.loads((output / "artifact_hashes.json").read_text())["artifacts"]
    readme = (output / "README.md").read_text()

    assert summary["certified"] is False
    assert "Decimal.exp rounded-nearest" in summary["arithmetic_contract"]
    assert summary["dense_mass_curve_and_discrepancy_boundary_covered_by_32_boxes"] is True
    assert "240-digit Decimal" in summary["dense_coverage_oracle"]
    assert protocol["schema"].endswith("v2")
    assert "adjacent Decimal endpoints" in readme
    assert "not establish that the mass interval" in readme
    assert "do not validate any production receipt" in readme
    assert (output / "mass_union_enclosure.png").is_file()
    assert set(manifest) >= {"README.md", "mass_union_enclosure.png", "protocol.json"}
    for name, expected in manifest.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
