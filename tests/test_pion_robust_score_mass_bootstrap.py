from __future__ import annotations

import hashlib
import json
from decimal import Decimal

import numpy as np
import pytest

from tasks.pion_projection.robust_score_mass_bootstrap_diagnostic import (
    MASS_DOMAIN,
    _interval_arm,
    build_synthetic_panel,
    run,
)
from tasks.pion_projection.robust_score_mass_bootstrap_interval import (
    complete_risk_ratio_interval,
    complete_risk_jet,
)
from tasks.pion_projection.statistics import risk


def test_complete_risk_interval_tracks_statistics_risk_point_ratios() -> None:
    panel = build_synthetic_panel()
    local, candidate = map(_interval_arm, (panel["arms"]["local"], panel["arms"]["candidate"]))
    for mass in np.linspace(float(MASS_DOMAIN[0]), float(MASS_DOMAIN[1]), 9):
        local_risk = risk(
            panel["arms"]["local"]["data_blocks"], [1.0], mass,
            panel["bootstrap_masses"], panel["index"], panel["config"],
            require_valid=False, late_inverse=panel["arms"]["local"]["inverse"],
        )["risk"]
        candidate_risk = risk(
            panel["arms"]["candidate"]["data_blocks"], [1.0], mass,
            panel["bootstrap_masses"], panel["index"], panel["config"],
            require_valid=False, late_inverse=panel["arms"]["candidate"]["inverse"],
        )["risk"]
        point_ratio = local_risk / candidate_risk
        point = Decimal.from_float(float(mass))
        interval = complete_risk_ratio_interval(
            (point, point), local=local, candidate=candidate, method="taylor2",
        )
        assert float(interval[0]) - point_ratio < 1e-10
        assert point_ratio - float(interval[1]) < 1e-10


def test_complete_risk_jet_rejects_incomplete_or_nonfinite_panel() -> None:
    panel = build_synthetic_panel()
    arm = panel["arms"]["local"]
    kwargs = _interval_arm(arm)
    kwargs["bootstrap_masses"] = kwargs["bootstrap_masses"][:-1]
    with pytest.raises(ValueError, match="identical lengths"):
        complete_risk_jet((Decimal("0.40"), Decimal("0.40")), **kwargs)

    kwargs = _interval_arm(arm)
    kwargs["bootstrap_means"] = kwargs["bootstrap_means"].copy()
    kwargs["bootstrap_means"][0, 2] = np.nan
    with pytest.raises(ValueError, match="nonfinite"):
        complete_risk_jet((Decimal("0.40"), Decimal("0.40")), **kwargs)


def test_pairwise_variance_form_preserves_nonnegative_complete_risk() -> None:
    panel = build_synthetic_panel()
    local = _interval_arm(panel["arms"]["local"])
    risk_interval = complete_risk_jet((Decimal("0.40"), Decimal("0.41")), **local)[0]
    variance = local["bootstrap_variance"]
    assert risk_interval[0] >= variance[0] > 0


def test_bootstrap_mass_enclosure_smoke_writes_figure_and_hashes(tmp_path) -> None:
    out = tmp_path / "complete-risk"
    result = run(out, max_cells=2, target_width="0.10")
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["physical_score"] is None
    assert summary["bootstrap_draw_count"] == 12
    assert summary["scenario_denominator"]["planned"] == 2
    assert (out / "complete_risk_mass_profile.png").stat().st_size > 1000
    for name, digest in result["artifact_sha256"].items():
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == digest
    for name, digest in summary["source_sha256"].items():
        assert hashlib.sha256(run.__globals__["ROOT"].joinpath(name).read_bytes()).hexdigest() == digest
