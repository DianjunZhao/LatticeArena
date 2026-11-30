from __future__ import annotations

import json

import numpy as np

from tasks.wilson_loop import c_lane_invalid_completion_mbb_pilot as pilot


def test_ar1_panel_is_seed_deterministic_and_has_frozen_shape() -> None:
    scenario = {
        "rho": 0.4,
        "means": [0.4, 0.5, 0.6, 0.7],
        "standard_deviations": [0.01, 0.01, 0.01, 0.01],
        "cross_feature_correlation": 0.2,
    }
    first = pilot._draw_panel(scenario, 1729)
    second = pilot._draw_panel(scenario, 1729)

    assert first.shape == (pilot.N_CONFIG, 4)
    np.testing.assert_array_equal(first, second)
    assert np.all(np.isfinite(first))


def test_injected_failure_masks_are_nested_and_value_independent() -> None:
    estimates = np.arange(1000, dtype=float)
    estimates[17] = np.nan
    masks = pilot._inject_nested_failures(estimates, 2718)

    invalid_sets = {
        fraction: set(np.flatnonzero(~np.isfinite(masked)))
        for fraction, (masked, _injected) in masks.items()
    }
    assert invalid_sets[0.0] <= invalid_sets[0.005]
    assert invalid_sets[0.005] <= invalid_sets[0.01]
    assert invalid_sets[0.01] <= invalid_sets[0.0125]
    assert masks[0.005][1] == 50
    assert masks[0.01][1] == 100
    assert masks[0.0125][1] == 125
    assert all(17 in invalid for invalid in invalid_sets.values())


def test_hull_requires_every_frozen_block_length() -> None:
    component = {
        "status": "CONDITIONAL_VALID_ONLY_LINEAR_INTERVAL",
        "lower": 0.1,
        "upper": 0.11,
    }

    hull = pilot._hull_interval([component.copy() for _ in pilot.BLOCK_LENGTHS])
    assert hull["status"] == "CONDITIONAL_MBB_HULL_INTERVAL"
    assert hull["lower"] == 0.1
    assert hull["upper"] == 0.11
    try:
        pilot._hull_interval([component.copy()])
    except ValueError as exc:
        assert "every frozen block length" in str(exc)
    else:
        raise AssertionError("incomplete MBB hull unexpectedly accepted")


def test_small_pilot_writes_cell_denominators_plot_and_hashes(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(pilot, "SCENARIOS", {
        "regular": {
            "rho": 0.3,
            "means": [0.45, 0.55, 0.50, 0.60],
            "standard_deviations": [0.001] * 4,
            "cross_feature_correlation": 0.1,
        },
        "near_zero": {
            "rho": 0.5,
            "means": [0.40, 0.55, 0.50, 0.60],
            "standard_deviations": [0.001] * 4,
            "cross_feature_correlation": 0.1,
        },
    })
    monkeypatch.setattr(pilot, "N_CONFIG", 24)
    monkeypatch.setattr(pilot, "BURN_IN", 12)
    monkeypatch.setattr(pilot, "OUTER_PANELS", 3)
    monkeypatch.setattr(pilot, "BOOTSTRAP_DRAWS", 400)
    monkeypatch.setattr(pilot, "HALFWIDTH_TARGET", 10.0)
    monkeypatch.setattr(pilot, "INJECTED_FAILURE_FRACTIONS", (0.0, 0.005, 0.01, 0.0125))
    out = pilot.build(tmp_path / "pilot")

    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["status"] == "PILOT_SCREEN_ONLY_NOT_PRIMARY_CALIBRATION"
    assert summary["outer_denominator_per_scenario_method_failure_cell"]["planned"] == 3
    assert (out / "coverage_and_yield.png").is_file()
    assert (out / "artifact_hashes.json").is_file()
    assert (out / "scenario_summary.csv").is_file()

    import csv

    with (out / "scenario_summary.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == len(pilot.SCENARIOS) * 2 * len(pilot.INJECTED_FAILURE_FRACTIONS)
    for row in rows:
        assert int(row["outer_planned"]) == 3
        assert int(row["outer_valid"]) + int(row["outer_failed"]) + int(row["outer_abstained"]) == 3
