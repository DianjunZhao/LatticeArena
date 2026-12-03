"""Regression checks for continuous-mass interval enclosures and fail-closed behavior."""
from __future__ import annotations

import hashlib
import json
import csv
from decimal import Decimal, localcontext
from pathlib import Path

from tasks.pion_projection.robust_score_mass_interval import (
    add,
    enclose_continuous_mass,
    exp_negative,
    mul,
    periodic_shape,
    point,
    risk_ratio_interval,
    square,
    sub,
)
from tasks.pion_projection.robust_score_mass_interval_diagnostic import run


def _inside(value: Decimal, interval: tuple[Decimal, Decimal]) -> bool:
    return interval[0] <= value <= interval[1]


def test_outward_interval_primitives_enclose_exact_values():
    a = (Decimal("0.123456789012345678901"), Decimal("0.223456789012345678901"))
    b = (Decimal("1.234567890123456789"), Decimal("1.334567890123456789"))
    product = mul(a, b)
    with localcontext() as ctx:
        ctx.prec = 100
        assert product[0] <= a[0] * b[0]
        assert product[1] >= a[1] * b[1]
        difference = sub(a, b)
        assert difference[0] <= a[0] - b[1]
        assert difference[1] >= a[1] - b[0]
    squared = square((Decimal("-0.25"), Decimal("0.4")))
    assert squared == (Decimal(0), Decimal("0.16"))
    exp = exp_negative((Decimal("0.3"), Decimal("0.6")))
    with localcontext() as ctx:
        ctx.prec = 80
        for x in (Decimal("0.3"), Decimal("0.45"), Decimal("0.6")):
            assert _inside((-x).exp(), exp)
    assert add(point(1), point(2)) == point(3)


def test_periodic_shape_and_point_ratios_are_enclosed_on_mass_interval():
    mass_interval = (Decimal("0.30"), Decimal("0.60"))
    shape_bounds = periodic_shape(mass_interval, 3)
    with localcontext() as ctx:
        ctx.prec = 80
        for mass in (Decimal("0.30"), Decimal("0.45"), Decimal("0.60")):
            value = (-mass * 3).exp() + (-mass * 13).exp()
            assert _inside(value, shape_bounds)

    enclosure = enclose_continuous_mass(
        ground_mass=0.40, local_ratio=0.005, candidate_ratio=-2.74059669,
        target_ratio_width="0.05", max_cells=256,
    )
    assert enclosure["status"] == "CONTINUOUS_INTERVAL_ENCLOSED"
    outer = tuple(Decimal(x) for x in enclosure["global_risk_ratio_outer_enclosure"])
    assert outer[1] < 1
    with localcontext() as ctx:
        ctx.prec = 64
        for i in range(101):
            mass = Decimal("0.30") + Decimal("0.003") * i
            point_bound = risk_ratio_interval(
                (mass, mass), ground_mass=0.40,
                local_ratio=0.005, candidate_ratio=-2.74059669,
            )
            assert outer[0] <= point_bound[0]
            assert point_bound[1] <= outer[1]


def test_budget_retains_unresolved_mass_and_withholds_global_bound():
    result = enclose_continuous_mass(
        ground_mass=0.40, local_ratio=0.005, candidate_ratio=0.05,
        max_cells=1, target_ratio_width="0.000001",
    )
    assert result["status"] == "ABSTAIN_UNRESOLVED_SUBBOX"
    assert result["unresolved_count"] == 1
    assert result["global_risk_ratio_outer_enclosure"] is None
    assert result["unresolved_mass_intervals"][0][:2] == ["0.30", "0.60"]


def test_diagnostic_writes_hashed_figure_and_keeps_physical_score_null(tmp_path):
    out = tmp_path / "continuous-mass"
    summary = run(out, max_cells=32, target_width="0.5")
    assert summary["certified"] is False
    assert summary["physical_score"] is None
    assert summary["scenario_denominator"]["planned"] == 4
    assert summary["scenario_denominator"]["valid"] + summary["scenario_denominator"]["abstained"] == 4
    assert (out / "continuous_mass_departure_intervals.png").is_file()
    with (out / "mass_cells.csv").open(newline="", encoding="utf-8") as handle:
        cell_rows = list(csv.DictReader(handle))
    assert len(cell_rows) == summary["cell_denominator"]["planned"]
    assert sum(row["status"] != "ENCLOSED" for row in cell_rows) == summary["cell_denominator"]["abstained"]
    for name, expected in json.loads((out / "source_hashes.json").read_text()).items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected
    for name, expected in json.loads((out / "artifact_hashes.json").read_text())["artifacts"].items():
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == expected
