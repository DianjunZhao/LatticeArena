"""Tests for finite-reference Pion score envelopes; no physical data is used."""
import hashlib
import json
from pathlib import Path

import numpy as np

from tasks.pion_projection.robust_score import finite_reference_ratio_envelope
from tasks.pion_projection.robust_score_diagnostic import run


def _reversal_draws(draw_count=512):
    rng = np.random.default_rng(777)
    common = rng.normal(0.0, 0.015, size=(3, draw_count))
    baseline = np.exp(common)
    centers = np.asarray([2.0, 0.5, 0.75])[:, None]
    candidate = centers * np.exp(0.25 * common + rng.normal(0.0, 0.01, common.shape))
    return np.stack((baseline, candidate), axis=-1)


def test_finite_reference_family_contains_ranking_reversal_and_abstains_on_winner():
    result = finite_reference_ratio_envelope(
        ["early", "nominal", "late"], ["local", "candidate"], _reversal_draws(),
        baseline="local", alpha_reference=0.01, alpha_score=0.04,
    )
    assert result["status"] == "DIAGNOSTIC_ENVELOPE_COMPUTED"
    assert result["certified"] is False and result["physical_score"] is None
    item = result["candidates"]["candidate"]
    assert item["per_reference"][0]["simultaneous_ratio_interval"][1] < 1.0
    assert item["per_reference"][1]["simultaneous_ratio_interval"][0] > 1.0
    assert item["robust_risk_ratio_envelope"][0] < 1.0 < item["robust_risk_ratio_envelope"][1]
    assert item["status"] == "DIAGNOSTIC_ENVELOPE_CROSSES_EQUALITY"
    assert result["all_baseline_comparisons_decisive"] is False
    assert result["alpha_ledger"]["risk_family_size"] == 3
    assert result["denominators"] == {
        "planned": 3, "valid": 3, "failed": 0, "abstained": 0,
        "unit": "reference-shape x comparator interval",
    }


def test_ratio_envelope_is_common_scale_invariant_and_reference_order_invariant():
    draws = _reversal_draws()
    kwargs = dict(baseline="local", alpha_reference=0.01, alpha_score=0.04)
    original = finite_reference_ratio_envelope(
        ["early", "nominal", "late"], ["local", "candidate"], draws, **kwargs,
    )
    scaled = finite_reference_ratio_envelope(
        ["early", "nominal", "late"], ["local", "candidate"], 17.0 * draws, **kwargs,
    )
    reversed_rows = finite_reference_ratio_envelope(
        ["late", "nominal", "early"], ["local", "candidate"], draws[::-1], **kwargs,
    )
    np.testing.assert_allclose(
        original["candidates"]["candidate"]["robust_risk_ratio_envelope"],
        scaled["candidates"]["candidate"]["robust_risk_ratio_envelope"], rtol=1e-12,
    )
    np.testing.assert_allclose(
        original["candidates"]["candidate"]["robust_risk_ratio_envelope"],
        reversed_rows["candidates"]["candidate"]["robust_risk_ratio_envelope"], rtol=1e-12,
    )


def test_zero_candidate_risk_abstains_without_regularizing_denominator():
    draws = _reversal_draws(draw_count=256)
    draws[1, 3, 1] = 0.0
    result = finite_reference_ratio_envelope(
        ["early", "nominal", "late"], ["local", "candidate"], draws,
        baseline="local", alpha_reference=0.01, alpha_score=0.04,
    )
    assert result["status"] == "ABSTAIN_ZERO_OR_UNRESOLVED_RISK_DENOMINATOR"
    assert result["denominators"]["planned"] == 3
    assert result["denominators"]["valid"] == 0
    assert result["denominators"]["abstained"] == 3
    assert result["physical_score"] is None


def test_invalid_inputs_and_unallocated_alpha_fail_closed():
    bad_shape = finite_reference_ratio_envelope(
        ["a", "a"], ["base", "candidate"], np.ones((2, 8, 2)), baseline="base",
        alpha_reference=0.01, alpha_score=0.04,
    )
    assert bad_shape["status"] == "ABSTAIN_SCORE_INPUT"
    bad_alpha = finite_reference_ratio_envelope(
        ["a"], ["base", "candidate"], np.ones((1, 8, 2)), baseline="base",
        alpha_reference=0.03, alpha_score=0.04,
    )
    assert bad_alpha["status"] == "ABSTAIN_SCORE_INPUT"


def test_report_and_hashes(tmp_path):
    output = tmp_path / "robust-score"
    summary = run(output, draw_count=512)
    assert summary["classification"] == "SYNTHETIC_SCORE_ENVELOPE_MECHANICS_ONLY"
    assert summary["result"]["candidates"]["candidate"]["status"] == "DIAGNOSTIC_ENVELOPE_CROSSES_EQUALITY"
    assert (output / "reference_ratio_envelope.png").is_file()
    assert summary["shape_box_denominator"]["planned"] == 3
    assert summary["score_cell_denominator"]["planned"] == 3

    artifacts = json.loads((output / "artifact_hashes.json").read_text())["artifacts"]
    for name, expected in artifacts.items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    sources = json.loads((output / "source_hashes.json").read_text())
    for name, expected in sources.items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected
