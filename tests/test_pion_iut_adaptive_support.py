from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from tasks.pion_projection.bounded_block_risk_iut_adaptive_support import (
    iut_joint_markov_score_decision_adaptive_support,
)
from tasks.pion_projection.iut_adaptive_support_diagnostic import (
    _SOURCES,
    build as build_diagnostic,
)


def _hash(name: str) -> str:
    return hashlib.sha256(name.encode("utf-8")).hexdigest()


def _kwargs(**overrides):
    values = dict(
        valid_blocks=np.ones(64, dtype=bool),
        target_interval=[0.60, 2.40],
        prediction_domain=[0.1, 3.0],
        target_domain_policy="coverage_interval_subset_of_domain",
        score_scale_R=2.9,
        gamma_ps_lower=0.5,
        alpha_score=0.04,
        alpha_anchor=0.01,
        alpha_total=0.05,
        initial_law_mode="post_burn_in_tv",
        burn_in_blocks=8,
        initial_law_tv_bound=0.0001,
        anchor_score_shift_bound=0.003,
        gamma_ps_lower_receipt_sha256=_hash("gap"),
        dependence_evidence_receipt_sha256=_hash("dependence"),
        block_chain_receipt_sha256=_hash("blocks"),
        initial_law_receipt_sha256=_hash("initial-law"),
        anchor_shift_receipt_sha256=_hash("anchor-shift"),
        score_schedule_receipt_sha256=_hash("base-schedule"),
        target_set_coverage_receipt_sha256=_hash("target-set"),
        prediction_domain_receipt_sha256=_hash("domain"),
    )
    values.update(overrides)
    return values


def _arrays():
    rng = np.random.default_rng(20261201)
    reference = rng.uniform(0.2, 2.9, size=(64, 3))
    candidate = rng.uniform(0.2, 2.9, size=(64, 3))
    valid = np.ones(64, dtype=bool)
    valid[-1] = False
    reference[-1] = np.nan
    candidate[-1] = np.nan
    return reference, candidate, valid


def _call(reference, candidate, valid, **overrides):
    kwargs = _kwargs(valid_blocks=valid, **overrides)
    return iut_joint_markov_score_decision_adaptive_support(
        reference,
        candidate,
        adaptive_score_map_receipt_sha256=_hash("adaptive-map-v1"),
        **kwargs,
    )


def test_target_adaptive_lcb_matches_direct_affine_map_and_failure_denominator():
    reference, candidate, valid = _arrays()
    result = _call(reference, candidate, valid)

    assert result["schema"] == "pion-bounded-block-risk-target-adaptive-iut-v1"
    assert result["status"] == "CONDITIONAL_TARGET_ADAPTIVE_IUT_JOINT_ABSTAIN"
    assert result["certified"] is False and result["physical_score"] is None
    assert result["adaptive_score_map_receipt_sha256"] == _hash("adaptive-map-v1")
    assert result["block_denominators"] == {
        "planned_blocks": 64, "valid_blocks": 63, "failed_blocks": 1,
    }

    domain_lower, domain_upper = result["fixed_prediction_domain"]
    scale = 2.9
    tv = 0.0001
    shift = 0.003
    for j, comparison in enumerate(result["comparisons"]):
        assert comparison["interval_minimum_attained_at_endpoint"] is True
        for row in comparison["endpoint_bounds"]:
            target = row["target"]
            t = (target - domain_lower) / (domain_upper - domain_lower)
            m = max(t * t, (1 - t) ** 2)
            lam = (1 + m) / 2
            raw = ((target - reference[valid, j]) ** 2
                   - (target - candidate[valid, j]) ** 2) / scale**2
            assert np.max(np.abs(raw)) <= m + 1e-14
            failed_score_sum = -1.0
            raw_mean = (raw.sum() + failed_score_sum) / len(valid)
            assert row["raw_planned_sample_mean"] == pytest.approx(raw_mean)
            assert row["affine_scale_lambda"] == pytest.approx(lam)
            assert row["adaptive_lcb"] == pytest.approx(
                row["raw_planned_sample_mean"]
                - row["adaptive_radius_in_original_score_units"]
                - row["adaptive_tv_mean_penalty_in_original_score_units"]
                - shift,
                abs=2e-14,
            )


def test_upper_tail_opt_in_is_strictly_tighter_and_default_stays_two_sided():
    reference, candidate, valid = _arrays()
    historical = _call(reference, candidate, valid)
    one_sided = _call(reference, candidate, valid, deviation_tail="upper")
    assert historical["deviation_tail"] == "two_sided"
    assert one_sided["deviation_tail"] == "upper"
    for old_comparison, new_comparison in zip(
            historical["comparisons"], one_sided["comparisons"]):
        for old_endpoint, new_endpoint in zip(
                old_comparison["endpoint_bounds"],
                new_comparison["endpoint_bounds"]):
            assert new_endpoint["log_tail"] == pytest.approx(
                old_endpoint["log_tail"] - np.log(2.0)
            )
            assert new_endpoint["adaptive_radius_in_original_score_units"] < old_endpoint[
                "adaptive_radius_in_original_score_units"
            ]
            assert new_endpoint["adaptive_lcb"] > old_endpoint["adaptive_lcb"]


def test_concavity_makes_full_interval_minimum_equal_endpoint_minimum():
    reference, candidate, valid = _arrays()
    interval_result = _call(reference, candidate, valid)
    for j, comparison in enumerate(interval_result["comparisons"]):
        endpoints = comparison["endpoint_bounds"]
        endpoint_min = min(row["adaptive_lcb"] for row in endpoints)
        x0, x1 = [row["normalized_target_t"] for row in endpoints]
        y0, y1 = [row["adaptive_lcb"] for row in endpoints]
        for t in np.linspace(x0, x1, 31):
            target = 0.1 + float(t) * 2.9
            point = _call(reference, candidate, valid,
                          target_interval=[target, target])
            lcb = point["comparisons"][j]["endpoint_bounds"][0]["adaptive_lcb"]
            chord = (1 - (t - x0) / (x1 - x0)) * y0 + ((t - x0) / (x1 - x0)) * y1
            assert lcb >= chord - 2e-13
            assert lcb >= endpoint_min - 2e-13
        assert comparison["concave_envelope_minimum"] == pytest.approx(endpoint_min)


def test_missing_map_receipt_and_partial_target_domain_abstain_or_reject():
    reference, candidate, valid = _arrays()
    with pytest.raises(ValueError, match="adaptive_score_map_receipt_sha256"):
        iut_joint_markov_score_decision_adaptive_support(
            reference, candidate,
            adaptive_score_map_receipt_sha256="bad",
            **_kwargs(valid_blocks=valid),
        )
    partial = _call(reference, candidate, valid,
                    target_interval=[2.9, 3.1],
                    target_domain_policy="coverage_interval_subset_of_domain")
    assert partial["status"] == "ABSTAIN_TARGET_SET_NOT_CONTAINED_IN_DOMAIN"
    assert partial["comparisons"] == []
    assert partial["physical_score"] is None


def test_no_valid_blocks_keeps_failures_and_abstains():
    reference = np.full((5, 3), np.nan)
    candidate = np.full((5, 3), np.nan)
    valid = np.zeros(5, dtype=bool)
    result = _call(reference, candidate, valid)
    assert result["status"] == "ABSTAIN_NO_VALID_BLOCKS"
    assert result["comparisons"] == []
    assert result["block_denominators"] == {
        "planned_blocks": 5, "valid_blocks": 0, "failed_blocks": 5,
    }


def test_synthetic_profile_diagnostic_and_hashes(tmp_path):
    output = tmp_path / "adaptive-support"
    summary = build_diagnostic(output)
    assert summary["status"] == "SYNTHETIC_METHOD_DIAGNOSTIC_ONLY"
    assert summary["midpoint_best_case"]["adaptive_lcb"] == pytest.approx(
        0.04873556581146138, abs=2e-14
    )
    assert summary["midpoint_best_case"]["adaptive_pass"] is False
    assert summary["one_percent_failure_negative_control"]["block_denominators"] == {
        "planned_blocks": 4000, "valid_blocks": 3960, "failed_blocks": 40,
    }
    assert (output / "adaptive_vs_fixed_support.png").is_file()
    protocol = json.loads((output / "protocol.json").read_text())
    for name, path in _SOURCES.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == protocol["source_hashes"][name]
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    assert all(
        hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
        for name, digest in artifacts.items()
    )
