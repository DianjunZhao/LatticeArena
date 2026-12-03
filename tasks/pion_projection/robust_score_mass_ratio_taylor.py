"""Direct Taylor enclosure of the continuous-mass risk ratio.

The quotient is differentiated before its Taylor remainder is formed, so the
shared mass variable remains coupled across numerator and denominator.
Synthetic deterministic diagnostic only; no production Pion score is read.
"""
from __future__ import annotations

from decimal import Decimal
from typing import Any

from tasks.pion_projection.robust_score_mass_interval import (
    Interval,
    _binary,
    _interval_json,
    risk_ratio_interval,
    square,
    add,
    mul,
)
from tasks.pion_projection.robust_score_mass_taylor import (
    _departure_jet,
    _departure_taylor2_interval,
    _jet_div_positive,
    _midpoint_and_radius,
    _outward_width,
)


def risk_ratio_direct_taylor2_interval(
    mass: Interval,
    *,
    ground_mass: float,
    local_ratio: float,
    candidate_ratio: float,
    excited_mass: float = 0.90,
) -> Interval:
    """Bound D(local;m)/D(candidate;m) with one direct quotient Taylor model."""
    midpoint, radius = _midpoint_and_radius(mass)
    point_local = _departure_jet(
        (midpoint, midpoint), (Decimal(1), Decimal(1)),
        ground_mass=ground_mass, excited_ratio=local_ratio, excited_mass=excited_mass,
    )
    point_candidate = _departure_jet(
        (midpoint, midpoint), (Decimal(1), Decimal(1)),
        ground_mass=ground_mass, excited_ratio=candidate_ratio, excited_mass=excited_mass,
    )
    center_ratio = _jet_div_positive(point_local, point_candidate)

    whole_local_derivatives = _departure_jet(
        mass, (Decimal(1), Decimal(1)),
        ground_mass=ground_mass, excited_ratio=local_ratio, excited_mass=excited_mass,
    )
    whole_candidate_derivatives = _departure_jet(
        mass, (Decimal(1), Decimal(1)),
        ground_mass=ground_mass, excited_ratio=candidate_ratio, excited_mass=excited_mass,
    )
    # The jet's naive value interval can straddle zero through dependency even
    # when its Taylor model proves positivity. Tighten only the value component;
    # the derivative intervals remain those propagated over the whole cell.
    whole_local = (
        _departure_taylor2_interval(
            mass, ground_mass=ground_mass, excited_ratio=local_ratio,
            excited_mass=excited_mass,
        ),
        whole_local_derivatives[1], whole_local_derivatives[2],
    )
    whole_candidate = (
        _departure_taylor2_interval(
            mass, ground_mass=ground_mass, excited_ratio=candidate_ratio,
            excited_mass=excited_mass,
        ),
        whole_candidate_derivatives[1], whole_candidate_derivatives[2],
    )
    whole_ratio = _jet_div_positive(whole_local, whole_candidate)

    delta = (Decimal(0) - radius, radius)
    taylor = add(
        add(center_ratio[0], mul(center_ratio[1], delta)),
        mul(mul((Decimal("0.5"), Decimal("0.5")), whole_ratio[2]), square(delta)),
    )
    natural = risk_ratio_interval(
        mass, ground_mass=ground_mass, local_ratio=local_ratio,
        candidate_ratio=candidate_ratio, excited_mass=excited_mass,
    )
    result = max(natural[0], taylor[0]), min(natural[1], taylor[1])
    if result[0] > result[1]:
        raise ArithmeticError("natural and direct ratio Taylor enclosures are disjoint")
    return result


def enclose_continuous_mass_ratio_taylor2(
    *,
    ground_mass: float,
    local_ratio: float,
    candidate_ratio: float,
    mass_domain: tuple[str, str] = ("0.30", "0.60"),
    target_ratio_width: str = "0.05",
    max_cells: int = 1024,
) -> dict[str, Any]:
    """Adaptively subdivide using a Taylor model of the ratio itself."""
    left, right = map(Decimal, mass_domain)
    target = Decimal(target_ratio_width)
    if left < 0 or right <= left or target <= 0 or max_cells < 1:
        raise ValueError("invalid mass interval, target width, or cell budget")
    pending = [(left, right)]
    cells: list[dict[str, Any]] = []
    unresolved: list[tuple[Decimal, Decimal, str]] = []
    while pending:
        lo, hi = pending.pop()
        try:
            ratio = risk_ratio_direct_taylor2_interval(
                (lo, hi), ground_mass=ground_mass,
                local_ratio=local_ratio, candidate_ratio=candidate_ratio,
            )
            failure = ""
        except (ValueError, ZeroDivisionError) as exc:
            ratio, failure = None, str(exc)
        width = _outward_width(ratio) if ratio is not None else None
        if ratio is not None and width <= target:
            cells.append({"mass": (lo, hi), "ratio": ratio, "reason": ""})
            continue
        if len(cells) + len(pending) + 2 > max_cells:
            reason = "SUBDIVISION_BUDGET" if ratio is not None else failure
            unresolved.append((lo, hi, reason))
            if ratio is not None:
                cells.append({"mass": (lo, hi), "ratio": ratio, "reason": reason})
            continue
        midpoint, _ = _midpoint_and_radius((lo, hi))
        if midpoint in {lo, hi}:
            unresolved.append((lo, hi, "MASS_PRECISION_LIMIT"))
            continue
        pending.extend(((midpoint, hi), (lo, midpoint)))
    cells.sort(key=lambda row: row["mass"][0])
    unbounded_gap = any(reason != "SUBDIVISION_BUDGET" for _, _, reason in unresolved)
    outer = None
    if cells and not unbounded_gap:
        outer = min(row["ratio"][0] for row in cells), max(row["ratio"][1] for row in cells)
    return {
        "method": "direct_ratio_taylor2",
        "status": "CONTINUOUS_INTERVAL_ENCLOSED" if not unresolved else "ABSTAIN_UNRESOLVED_SUBBOX",
        "mass_domain": [str(left), str(right)],
        "target_ratio_width": str(target),
        "max_cells": max_cells,
        "cell_count": len(cells),
        "unresolved_count": len(unresolved),
        "unresolved_mass_intervals": [[str(lo), str(hi), reason]
                                       for lo, hi, reason in unresolved],
        "outer_enclosure_complete": outer is not None,
        "global_risk_ratio_outer_enclosure": _interval_json(outer) if outer else None,
        "global_score_outer_enclosure_100": (
            _interval_json((
                _binary(outer[0], Decimal(100), "mul", "ROUND_FLOOR"),
                _binary(outer[1], Decimal(100), "mul", "ROUND_CEILING"),
            )) if outer else None
        ),
        "cell_enclosures": [
            {"mass_interval": [str(row["mass"][0]), str(row["mass"][1])],
             "risk_ratio": _interval_json(row["ratio"]),
             "status": "UNRESOLVED" if row["reason"] else "ENCLOSED",
             "reason": row["reason"]}
            for row in cells
        ],
        "unresolved_without_ratio": [
            [str(lo), str(hi), reason] for lo, hi, reason in unresolved
            if not any(row["mass"] == (lo, hi) for row in cells)
        ],
        "limitations": [
            "synthetic deterministic amplitude-fit departure only; not Pion v1 risk or physical score",
            "Taylor quotient requires interval proof that candidate departure stays positive",
            "no bootstrap variance, dependent-block coverage, or PP/A4P inputs",
        ],
    }
