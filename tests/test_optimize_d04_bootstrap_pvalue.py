from __future__ import annotations

import csv
import json

import numpy as np
import pytest

from tasks.optimize_gaussian import d04_ar1_bootstrap_diagnostic as ar1
from tasks.optimize_gaussian import d04_parametric_bootstrap_diagnostic as parametric
from tasks.optimize_gaussian.d04_parametric_bootstrap_diagnostic import (
    _bootstrap_gof_fields,
    _bootstrap_pvalue_bracket,
    _bootstrap_upper_tail_pvalue,
)


def test_bootstrap_pvalue_matches_standard_rank_rule_when_no_fit_fails():
    assert _bootstrap_upper_tail_pvalue(
        exceedances=7, valid_draws=199, failed_draws=0,
        planned_draws=199, minimum_valid_draws=180,
    ) == pytest.approx(8 / 200)


def test_failed_refits_are_conservative_upper_tail_exceedances():
    assert _bootstrap_upper_tail_pvalue(
        exceedances=5, valid_draws=197, failed_draws=2,
        planned_draws=199, minimum_valid_draws=180,
    ) == pytest.approx(8 / 200)


def test_bootstrap_pvalue_abstains_below_minimum_valid_draw_count():
    assert _bootstrap_upper_tail_pvalue(
        exceedances=5, valid_draws=179, failed_draws=20,
        planned_draws=199, minimum_valid_draws=180,
    ) is None


def test_bootstrap_pvalue_rejects_unclosed_denominators():
    with pytest.raises(ValueError, match="counts do not close"):
        _bootstrap_upper_tail_pvalue(
            exceedances=5, valid_draws=197, failed_draws=1,
            planned_draws=199, minimum_valid_draws=180,
        )


@pytest.mark.parametrize(
    ("exceedances", "failures", "bracket", "status"),
    [
        (0, 2, (0.005, 0.015), "INCONCLUSIVE_COMPLETION_CROSSES_ALPHA"),
        (0, 1, (0.005, 0.01), "INCONCLUSIVE_COMPLETION_CROSSES_ALPHA"),
        (0, 0, (0.005, 0.005), "REJECT"),
        (1, 0, (0.01, 0.01), "NOT_REJECTED"),
        (1, 2, (0.01, 0.02), "NOT_REJECTED"),
        (7, 0, (0.04, 0.04), "NOT_REJECTED"),
    ],
)
def test_bootstrap_gof_uses_both_endpoints(exceedances, failures, bracket, status):
    actual = _bootstrap_pvalue_bracket(exceedances, 199 - failures, failures, 199, 180)
    assert actual == pytest.approx(bracket)
    result = _bootstrap_gof_fields("bootstrap", actual, observed_fit_valid=True, calibrated=True)
    assert result["bootstrap_completion_status"] == status
    assert result["bootstrap_gof_gate_status"] == status


def test_bootstrap_gof_abstains_when_uncalibrated_or_draws_insufficient():
    full = _bootstrap_gof_fields("bootstrap", (0.04, 0.04), observed_fit_valid=True)
    assert full["bootstrap_completion_status"] == "NOT_REJECTED"
    assert full["bootstrap_gof_gate_status"] == "INCONCLUSIVE_UNCALIBRATED"
    small = _bootstrap_pvalue_bracket(0, 179, 20, 199, 180)
    result = _bootstrap_gof_fields(
        "bootstrap", small, observed_fit_valid=True, calibrated=True,
        unavailable_reason="INSUFFICIENT_VALID_DRAWS",
    )
    assert small is None
    assert result["bootstrap_gof_gate_status"] == "INCONCLUSIVE_INSUFFICIENT_VALID_DRAWS"


@pytest.mark.parametrize("diagnostic", [parametric, ar1])
@pytest.mark.parametrize("observed_failed", [False, True])
def test_report_records_completion_bracket_and_observed_fit_failure(
    diagnostic, observed_failed, tmp_path, monkeypatch,
):
    monkeypatch.setattr(diagnostic, "OUTER_PANELS", 1)
    monkeypatch.setattr(diagnostic, "CONFIGURATIONS", 4)
    monkeypatch.setattr(diagnostic.generator, "_truth_mean", lambda *_: np.zeros(2))
    monkeypatch.setattr(diagnostic.generator, "_noise_covariance", lambda *_: np.eye(2))
    monkeypatch.setattr(parametric, "_fitted_null_mean", lambda *_: np.zeros(2))
    monkeypatch.setattr(parametric, "_regularize_sample_covariance", lambda *_: (np.eye(2), 1e-12))
    monkeypatch.setattr(ar1, "_estimate_common_rho", lambda *_: 0.3)
    calls = 0

    def fit_sample(_):
        nonlocal calls
        calls += 1
        if calls == 1:
            status = "failed" if observed_failed else "valid"
            return {"status": status, "chi2": 2.0, "gof_p_approx": 0.5}, None, None, None
        if (calls - 2) % 199 < 2:
            return {"status": "failed"}, None, None, None
        return {"status": "valid", "chi2": 1.0}, None, None, None

    monkeypatch.setattr(parametric, "_fit_sample", fit_sample)
    output = tmp_path / "report"
    diagnostic.build(output)
    with (output / "panel_results.csv").open(newline="", encoding="utf-8") as stream:
        [panel] = list(csv.DictReader(stream))
    with (output / "bootstrap_draw_results.csv").open(newline="", encoding="utf-8") as stream:
        draws = list(csv.DictReader(stream))
    summary = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    if diagnostic is parametric:
        methods = ["parametric_bootstrap"]
        denominator_keys = ["bootstrap_outer"]
    else:
        methods = ["iid_bootstrap", "estimated_ar1_bootstrap"]
        denominator_keys = [f"{method}_outer" for method in methods]
    for method, denominator_key in zip(methods, denominator_keys):
        denominator = summary["denominators"][denominator_key]
        assert denominator["planned"] == sum(denominator[k] for k in ("valid", "failed", "abstained"))
        if observed_failed:
            assert panel[f"{method}_p_lower"] == panel[f"{method}_p_upper"] == ""
            assert panel[f"{method}_gof_gate_status"] == "INCONCLUSIVE_OBSERVED_FIT_FAILURE"
            assert denominator["failed"] == 1
        else:
            assert float(panel[f"{method}_p_lower"]) == pytest.approx(0.005)
            assert float(panel[f"{method}_p_upper"]) == pytest.approx(0.015)
            assert panel[f"{method}_gof_gate_status"] == "INCONCLUSIVE_COMPLETION_CROSSES_ALPHA"
    assert len(draws) == (0 if observed_failed else 199 * len(methods))
    assert summary["generator"]["bootstrap_gof_calibrated"] is False
    assert summary["reference_gate"]["abstained"] == 1
    assert summary["physical_score"] is None
