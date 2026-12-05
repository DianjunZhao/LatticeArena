import json

from tasks.pion_projection.bounded_block_risk_coverage_receipt import (
    SOURCE_REPORT,
    build_report,
)


def test_receipt_overlay_reuses_saved_report_without_running_mc(tmp_path, monkeypatch):
    from tasks.pion_projection import bounded_block_risk_coverage_mc as mc

    def unexpected_simulation(*args, **kwargs):
        raise AssertionError("receipt overlay must not rerun the Monte Carlo")

    monkeypatch.setattr(mc, "simulate_cell", unexpected_simulation)
    output = tmp_path / "coverage-receipt"
    result = build_report(output, source=SOURCE_REPORT)

    assert result["status"] == "SAVED_SYNTHETIC_REPORT_RECEIPT_ONLY"
    assert result["physical_score"] is None
    assert result["receipt"]["status"] == "complete"
    assert result["receipt"]["scenario"]["seed"] is None
    assert result["receipt"]["scenario"]["assumptions"]

    denominators = result["receipt"]["denominators"]
    assert denominators["scenario_cell"]["planned"] == 30
    assert denominators["monte_carlo_replicate"]["planned"] == 150000
    assert denominators["monte_carlo_replicate"]["valid"] == 150000
    assert denominators["paired_planned_block_event"]["failed"] > 0
    assert denominators["candidate_family_block_score"]["failed"] > 0
    assert (output / "source_report/coverage_by_dependence.png").is_file()
    assert "150,000-replicate Monte Carlo was not rerun" in (output / "README.md").read_text()
