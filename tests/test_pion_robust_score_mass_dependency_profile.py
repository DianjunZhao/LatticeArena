from __future__ import annotations

import hashlib
import json

from tasks.pion_projection.robust_score_mass_bootstrap_dependency_profile import run
from tasks.pion_projection.robust_score_mass_bootstrap_diagnostic import (
    _array_hash,
    build_synthetic_panel,
)


def test_dependency_profile_keeps_panel_fixed_and_records_budget_pressure(tmp_path) -> None:
    output = tmp_path / "dependency-profile"
    result = run(
        output,
        max_cells_values=(2, 8),
        ratio_width_values=("0.01", "0.25"),
    )
    summary = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    assert summary["physical_score"] is None
    assert summary["denominator"]["planned"] == 4
    assert len(summary["profile_rows"]) == 4
    assert len({row["panel_identity_sha256"] for row in summary["profile_rows"]}) == 1
    expected_panel = build_synthetic_panel()
    assert summary["panel_identity"]["blocks_sha256"] == _array_hash(expected_panel["data"])
    assert summary["panel_identity"]["bootstrap_indices_sha256"] == _array_hash(expected_panel["index"])
    assert summary["panel_identity"]["bootstrap_masses_sha256"] == _array_hash(
        expected_panel["bootstrap_masses"],
    )
    assert len({summary["panel_identity"][key] for key in (
        "blocks_sha256", "bootstrap_indices_sha256", "bootstrap_masses_sha256",
        "local_mean_sha256", "candidate_mean_sha256", "local_inverse_sha256",
        "candidate_inverse_sha256",
    )}) == 7
    assert (output / "dependency_pressure.png").stat().st_size > 1000
    assert (output / "cells.csv").stat().st_size > 100
    for name, digest in summary["artifact_sha256"].items():
        assert hashlib.sha256((output / name).read_bytes()).hexdigest() == digest
    for name, digest in summary["source_sha256"].items():
        assert hashlib.sha256(run.__globals__["ROOT"].joinpath(name).read_bytes()).hexdigest() == digest
