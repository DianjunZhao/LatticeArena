import hashlib
import json

import numpy as np

from tasks.pion_projection.iut_adaptive_support_initial_tv_sign_diagnostic import (
    POST_BURN_IN_TV,
    ROOT,
    _one_sign,
    build,
)


def test_signed_initial_tv_uses_same_absolute_alpha_and_mean_penalties():
    positive = _one_sign(
        np.random.default_rng(331), shift_sign=1, blocks=128, replicates=40,
    )
    negative = _one_sign(
        np.random.default_rng(332), shift_sign=-1, blocks=128, replicates=40,
    )
    assert positive["stationary_alpha_after_tv"] == 0.035
    assert negative["stationary_alpha_after_tv"] == 0.035
    assert positive["adaptive_raw_tv_mean_penalty"] == (
        negative["adaptive_raw_tv_mean_penalty"]
    )
    assert positive["fixed_support_raw_tv_mean_penalty"] == (
        negative["fixed_support_raw_tv_mean_penalty"]
    )
    assert positive["exact_finite_plan_raw_mean_shift_at_m_star"] > 0
    assert negative["exact_finite_plan_raw_mean_shift_at_m_star"] < 0
    assert positive["target_coverage"] == negative["target_coverage"] == 1.0
    assert positive["target_coverage_denominator"]["valid_covered"] == 40
    assert negative["block_denominator_per_replicate"]["failed"] == 0


def test_signed_tv_report_hashes_and_text(tmp_path):
    output = build(tmp_path / "signed-tv", blocks=96, replicates=24, seed=11)
    protocol = json.loads((output / "protocol.json").read_text())
    for item in protocol["source_hashes"].values():
        assert hashlib.sha256((ROOT / item["path"]).read_bytes()).hexdigest() == item["sha256"]
    for name, expected in json.loads((output / "artifact_hashes.json").read_text()).items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == expected
    summary = json.loads((output / "summary.json").read_text())
    assert [row["initial_shift_sign"] for row in summary["rows"]] == [1, -1]
    assert summary["global_denominators"]["physical_score"] == {
        "planned": 0, "valid": 0, "failed": 0, "abstained": 0,
    }
    assert (output / "initial_tv_sign_stress.png").is_file()
    assert "positive and negative scored-path initial-law shifts" in (
        output / "README.md"
    ).read_text()
