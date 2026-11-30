import hashlib
import json

import numpy as np

from tasks.pion_projection.bounded_block_risk_iut_adaptive_support import (
    iut_joint_markov_score_decision_adaptive_support,
)
from tasks.pion_projection.iut_adaptive_support_markov_calibration_diagnostic import (
    ANCHOR_SHIFT,
    DOMAIN,
    M_STAR,
    POST_BURN_IN_TV,
    ROOT,
    _route_decisions,
    _simulate_two_state_counts,
    _canonical_sha,
    build,
)
from tasks.pion_projection.bounded_block_risk_markov_varying import (
    time_varying_markov_radius_from_gap_bound,
)


def _receipt(character: str) -> str:
    return character * 64


def test_markov_diagnostic_uses_exact_gap_tv_penalty_and_full_denominators():
    rng = np.random.default_rng(202612021)
    means = [0.05, 0.20, 0.20]
    blocks = 160
    counts, first = _simulate_two_state_counts(
        rng, means=means, rho=0.5, blocks=blocks, replicates=48,
        initial_tv=POST_BURN_IN_TV,
    )
    result = _route_decisions(
        counts=counts, first_plus=first, blocks=blocks,
        rho=0.5, initial_tv=POST_BURN_IN_TV, miss_probability=0.0,
        rng=np.random.default_rng(202612022),
    )
    assert result["gamma_ps_exact"] == 0.75
    assert result["stationary_alpha_after_tv"] == 0.035
    assert result["target_coverage"] == 1.0
    assert result["target_coverage_denominator"] == {
        "planned": 48, "valid_covered": 48, "failed": 0, "abstained": 0,
    }
    assert result["block_denominator_per_replicate"] == {
        "planned": blocks, "valid": blocks, "failed": 0, "abstained": 0,
    }
    expected_radius = time_varying_markov_radius_from_gap_bound(
        blocks=blocks, gamma_ps_lower=0.75, family=1,
        alpha_stationary=0.035,
    )["radius"]
    assert result["gap_radius_unit_support"] == expected_radius
    assert result["midpoint_adaptive_tv_mean_penalty"] == (
        2.0 * result["midpoint_lambda"] * POST_BURN_IN_TV
    )
    assert result["exact_finite_plan_tv_shift_raw_at_m_star"] < (
        result["worst_case_finite_plan_tv_penalty_raw_at_m_star"]
    )
    assert result["anchor_common_bias_shift_original_units"] == ANCHOR_SHIFT


def test_markov_diagnostic_endpoint_lcb_matches_opt_in_reducer():
    rng = np.random.default_rng(202612023)
    blocks = 96
    counts, first = _simulate_two_state_counts(
        rng, means=[0.09], rho=0.5, blocks=blocks, replicates=1,
        initial_tv=POST_BURN_IN_TV,
    )
    state = np.zeros(blocks, dtype=bool)
    # Reconstruct an exact score path with the same count by using the draw
    # routine's deterministic RNG sequence for one comparison.
    p = (0.09 + 0.25) / 0.5
    single_rng = np.random.default_rng(202612023)
    state[0] = single_rng.random() < p + POST_BURN_IN_TV
    for index in range(1, blocks):
        transition = p + (1 - p) * 0.5 if state[index - 1] else p * (1 - 0.5)
        state[index] = single_rng.random() < transition
    assert int(counts[0, 0]) == int(state.sum())
    reference = np.where(state, 3.0, M_STAR)[:, None]
    candidate = np.where(state, M_STAR, 3.0)[:, None]
    kwargs = {
        "valid_blocks": np.ones(blocks, dtype=bool),
        "target_interval": [M_STAR, M_STAR],
        "prediction_domain": DOMAIN,
        "target_domain_policy": "coverage_interval_subset_of_domain",
        "score_scale_R": 2.9,
        "gamma_ps_lower": 0.75,
        "alpha_score": 0.04,
        "alpha_anchor": 0.01,
        "alpha_total": 0.05,
        "initial_law_mode": "post_burn_in_tv",
        "burn_in_blocks": 2,
        "initial_law_tv_bound": POST_BURN_IN_TV,
        "anchor_score_shift_bound": ANCHOR_SHIFT,
        "gamma_ps_lower_receipt_sha256": _receipt("a"),
        "dependence_evidence_receipt_sha256": _receipt("b"),
        "block_chain_receipt_sha256": _receipt("c"),
        "initial_law_receipt_sha256": _receipt("d"),
        "anchor_shift_receipt_sha256": _receipt("e"),
        "score_schedule_receipt_sha256": _receipt("f"),
        "target_set_coverage_receipt_sha256": _receipt("1"),
        "prediction_domain_receipt_sha256": _receipt("2"),
    }
    result = iut_joint_markov_score_decision_adaptive_support(
        reference, candidate,
        adaptive_score_map_receipt_sha256=_receipt("9"),
        **kwargs,
    )
    endpoint_lcb = result["comparisons"][0]["endpoint_bounds"][0]["adaptive_lcb"]
    sampled_mean = float(np.mean(np.where(state, 0.25, -0.25)))
    radius = result["comparisons"][0]["endpoint_bounds"][0][
        "adaptive_radius_in_original_score_units"
    ] / result["comparisons"][0]["endpoint_bounds"][0]["affine_scale_lambda"]
    lam = result["comparisons"][0]["endpoint_bounds"][0]["affine_scale_lambda"]
    expected = sampled_mean - lam * (radius + 2 * POST_BURN_IN_TV) - ANCHOR_SHIFT
    assert np.isclose(endpoint_lcb, expected, rtol=0.0, atol=5e-16)
    assert result["physical_score"] is None


def test_markov_report_builds_hash_bound_plot_and_text(tmp_path):
    output = build(tmp_path / "markov-screen", blocks=80, replicates=20, seed=22)
    source_hashes = json.loads((output / "source_hashes.json").read_text())
    for item in source_hashes.values():
        path = ROOT / item["path"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == item["sha256"]
    artifacts = json.loads((output / "artifact_hashes.json").read_text())
    for name, expected in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    summary = json.loads((output / "summary.json").read_text())
    assert summary["global_denominators"]["physical_score"] == {
        "planned": 0, "valid": 0, "failed": 0, "abstained": 0,
    }
    assert len(summary["scenarios"]) == 6
    binding = json.loads((output / "binding_manifest.json").read_text())
    assert binding["receipt_sha256"] == _canonical_sha(binding["payload"])
    changed = dict(binding["payload"])
    changed["ordered_block_ids_sha256"] = "0" * 64
    assert binding["receipt_sha256"] != _canonical_sha(changed)
    assert (output / "markov_null_power_and_penalties.png").is_file()
    assert "synthetic two-state Markov calibration" in (
        output / "README.md"
    ).read_text()
