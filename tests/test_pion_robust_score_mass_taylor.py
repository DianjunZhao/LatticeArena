from __future__ import annotations

import hashlib
import json
from decimal import Decimal

import pytest

from tasks.pion_projection.robust_score_mass_interval import risk_ratio_interval
from tasks.pion_projection.robust_score_mass_taylor import (
    _departure_taylor2_interval,
    enclose_continuous_mass_taylor2,
    risk_ratio_taylor2_interval,
)


def _contains(outer: tuple[Decimal, Decimal], inner: tuple[Decimal, Decimal]) -> bool:
    return outer[0] <= inner[0] and inner[1] <= outer[1]


def test_taylor2_tightens_natural_interval_and_contains_point_checks() -> None:
    mass_interval = (Decimal("0.405"), Decimal("0.4055"))
    kwargs = {"ground_mass": 0.4, "local_ratio": 0.005, "candidate_ratio": 0.05}
    natural = risk_ratio_interval(mass_interval, **kwargs)
    taylor2 = risk_ratio_taylor2_interval(mass_interval, **kwargs)
    assert _contains(natural, taylor2)

    for i in range(21):
        mass = mass_interval[0] + (mass_interval[1] - mass_interval[0]) * Decimal(i) / 20
        point_ratio = risk_ratio_interval((mass, mass), **kwargs)
        assert _contains(taylor2, point_ratio)


def test_taylor2_departure_enclosure_is_inside_natural_enclosure() -> None:
    from tasks.pion_projection.robust_score_mass_interval import _risk_interval

    interval = (Decimal("0.405"), Decimal("0.4055"))
    for ratio in (0.005, 0.05):
        natural = _risk_interval(interval, ground_mass=0.4, excited_ratio=ratio)
        taylor2 = _departure_taylor2_interval(
            interval, ground_mass=0.4, excited_ratio=ratio,
        )
        assert _contains(natural, taylor2)


def test_taylor2_retains_full_budget_leaf_as_abstention() -> None:
    result = enclose_continuous_mass_taylor2(
        ground_mass=0.4, local_ratio=0.005, candidate_ratio=0.05,
        mass_domain=("0.405", "0.4055"), target_ratio_width="0.05", max_cells=1,
    )
    assert result["status"] == "ABSTAIN_UNRESOLVED_SUBBOX"
    assert result["cell_count"] == 1
    assert result["unresolved_count"] == 1
    assert result["unresolved_mass_intervals"][0][:2] == ["0.405", "0.4055"]
    # The interval is mathematically bounded but does not meet the requested width.
    assert result["outer_enclosure_complete"] is True


def test_taylor2_fails_closed_when_candidate_risk_is_not_proven_positive() -> None:
    with pytest.raises(ZeroDivisionError, match="not proven positive"):
        risk_ratio_taylor2_interval(
            (Decimal("0.400"), Decimal("0.410")), ground_mass=0.4,
            local_ratio=0.005, candidate_ratio=0.05,
        )


def test_natural_vs_taylor2_runner_writes_plot_and_hashes(tmp_path) -> None:
    from tasks.pion_projection.robust_score_mass_taylor_diagnostic import run

    output = tmp_path / "mass_taylor_report"
    result = run(output, max_cells=4, target_width="0.05")
    summary = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    assert summary["physical_score"] is None
    assert summary["scenario_denominator"]["planned"] == 8
    assert (output / "mass_interval_method_comparison.png").stat().st_size > 1000
    assert (output / "mass_cells.csv").is_file()
    for name, digest in result["artifact_sha256"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    for name, digest in summary["source_sha256"].items():
        assert hashlib.sha256((run.__globals__["ROOT"] / name).read_bytes()).hexdigest() == digest
