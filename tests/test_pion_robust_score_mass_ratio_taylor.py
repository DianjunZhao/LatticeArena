from __future__ import annotations

from decimal import Decimal

from tasks.pion_projection.robust_score_mass_interval import risk_ratio_interval
from tasks.pion_projection.robust_score_mass_ratio_taylor import (
    risk_ratio_direct_taylor2_interval,
)
from tasks.pion_projection.robust_score_mass_taylor import risk_ratio_taylor2_interval


def _contains(outer, inner):
    return outer[0] <= inner[0] and inner[1] <= outer[1]


def test_direct_ratio_taylor_is_sound_but_not_tighter_than_component_taylor() -> None:
    mass = (Decimal("0.405"), Decimal("0.4055"))
    kwargs = {"ground_mass": 0.4, "local_ratio": 0.005, "candidate_ratio": 0.05}
    natural = risk_ratio_interval(mass, **kwargs)
    components = risk_ratio_taylor2_interval(mass, **kwargs)
    direct = risk_ratio_direct_taylor2_interval(mass, **kwargs)
    assert _contains(natural, direct)
    assert _contains(natural, components)
    assert direct[1] - direct[0] > components[1] - components[0]

    for i in range(21):
        point = mass[0] + (mass[1] - mass[0]) * Decimal(i) / 20
        point_ratio = risk_ratio_interval((point, point), **kwargs)
        assert _contains(direct, point_ratio)


def test_direct_ratio_taylor_abstains_if_denominator_positivity_is_unproved() -> None:
    import pytest

    with pytest.raises(ZeroDivisionError, match="not proven positive"):
        risk_ratio_direct_taylor2_interval(
            (Decimal("0.400"), Decimal("0.410")), ground_mass=0.4,
            local_ratio=0.005, candidate_ratio=0.05,
        )
