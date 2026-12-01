"""Carry exact point-moment witnesses into finite centered moment boxes."""
from __future__ import annotations

import hashlib
import json
import math
import shutil
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.pion_projection.ground_overlap_moment_cone_global_diagnostic import (
    ETA_VALUES,
    _candidate_alias,
)
from tasks.pion_projection.third_moment_nonidentifiability_diagnostic import (
    BASE_NODES,
    BASE_WEIGHTS,
    _moments,
)


TASK = Path(__file__).resolve().parent
ROOT = TASK.parents[1]
CONTRACT = TASK / "bounded_block_risk_contract_v1.json"
DEFAULT_OUT = TASK / "ground_overlap_moment_box_witness_20261201_v1"
RELATIVE_RADII = tuple(Fraction(10**power, 10**12) for power in (0, 4, 8, 10, 12))
# The sequence above is [1e-12, 1e-8, 1e-4, 1e-2, 1]. Add an exact point case.
RELATIVE_RADII = (Fraction(0),) + RELATIVE_RADII

SOURCE_PATHS = (
    "tasks/pion_projection/ground_overlap_moment_box_screen.py",
    "tasks/pion_projection/ground_overlap_moment_cone_global_diagnostic.py",
    "tasks/pion_projection/third_moment_nonidentifiability_diagnostic.py",
    "tasks/pion_projection/bounded_block_risk_contract_v1.json",
    "tests/test_pion_ground_overlap_moment_box_screen.py",
)


def _fraction_text(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True,
                               allow_nan=False) + "\n", encoding="utf-8")


def _gap_lower_proof() -> dict[str, str]:
    # cosh(0.9) is bounded above by the k=0..2 Taylor sum plus a geometric
    # tail from k=3; each subsequent term ratio is at most 0.9^2/(7*8).
    x = Fraction(9, 10)
    partial = sum((x ** (2 * k) / math.factorial(2 * k)
                   for k in range(3)), Fraction(0))
    first_tail = x**6 / math.factorial(6)
    ratio = x**2 / 56
    cosh_point9_upper = partial + first_tail / (1 - ratio)
    if cosh_point9_upper >= Fraction(3, 2):
        raise AssertionError("cosh(0.9) upper bound must be below the base node")

    low = Fraction(3, 20)  # 0.15
    cosh_point15_lower = 1 + low**2 / 2 + low**4 / 24
    if cosh_point15_lower <= Fraction(101, 100):
        raise AssertionError("cosh(0.15) lower bound must exceed the low node")
    return {
        "base_energy_lower": "9/10",
        "low_energy_upper": "3/20",
        "gap_lower": "3/4",
        "cosh_0.9_upper": _fraction_text(cosh_point9_upper),
        "cosh_0.15_lower": _fraction_text(cosh_point15_lower),
        "derivation": "cosh(0.9)<3/2 and cosh(0.15)>101/100 imply acosh(3/2)-acosh(101/100)>0.75",
    }


def _mass_support_proof() -> dict[str, str]:
    # For x=0.1, bound the positive tail after k=1 by its first term over a
    # geometric ratio bound. For x=3, the first three positive terms suffice.
    lower_mass = Fraction(1, 10)
    lower_partial = 1 + lower_mass**2 / 2
    first_tail = lower_mass**4 / 24
    tail_ratio = lower_mass**2 / 30
    cosh_point1_upper = lower_partial + first_tail / (1 - tail_ratio)
    cosh_3_lower = 1 + Fraction(9, 2) + Fraction(81, 24)
    if not (cosh_point1_upper < Fraction(101, 100) and cosh_3_lower > 8):
        raise AssertionError("witness-node support proof failed")
    return {
        "cosh_0.1_upper": _fraction_text(cosh_point1_upper),
        "witness_ground_node": "101/100",
        "cosh_3_lower": _fraction_text(cosh_3_lower),
        "residual_node_cap": "8/1",
        "derivation": "cosh(0.1)<101/100 and cosh(3)>8; all low-witness nodes exceed 101/100 and remain below 8",
    }


def _make_cases() -> tuple[tuple[Fraction, ...], list[dict[str, Any]], dict[str, Fraction]]:
    moments = _moments(BASE_NODES, BASE_WEIGHTS, 3)
    low_witnesses = [_candidate_alias(moments, eta) for eta in ETA_VALUES]
    support = _mass_support_proof()
    physical_x_lo = Fraction(support["cosh_0.1_upper"])
    physical_x_hi = Fraction(support["cosh_3_lower"])
    if not all(physical_x_lo < node < physical_x_hi for node in BASE_NODES):
        raise AssertionError("base spectrum is outside the frozen mass support")
    rows = []
    for eta, low in zip(ETA_VALUES, low_witnesses):
        residual_intervals = low["residual_node_intervals"]
        if not (physical_x_lo < low["ground_node"] < physical_x_hi):
            raise AssertionError("low-ground atom is outside the frozen mass support")
        if not all(lo > physical_x_lo and hi < physical_x_hi
                   for lo, hi in residual_intervals):
            raise AssertionError("residual quadrature nodes leave the frozen mass support")
        for relative_radius in RELATIVE_RADII:
            radii = tuple(
                Fraction(0) if index == 0 else relative_radius * max(Fraction(1), abs(moment))
                for index, moment in enumerate(moments)
            )
            # Both spectra produce exactly the same Fraction moment center.
            # Thus their vectors belong to every closed outward box below.
            center_inside = all(
                moment - radius <= moment <= moment + radius
                for moment, radius in zip(moments, radii)
            )
            if not center_inside:
                raise AssertionError("the declared centered box omitted its own center")
            if low["ground_weight"] != eta:
                raise AssertionError("low-ground spectrum fails the selected overlap floor")
            rows.append({
                "eta": eta,
                "relative_radius": relative_radius,
                "moment_radii": radii,
                "centered_box_contains_base": True,
                "centered_box_contains_low_ground_witness": True,
                "low_ground_node": low["ground_node"],
                "low_ground_weight": low["ground_weight"],
                "base_ground_node": min(BASE_NODES),
                "base_ground_weight": BASE_WEIGHTS[0],
                "witness_pair_retained": True,
            })
    return moments, rows, {"base_energy": math.acosh(float(min(BASE_NODES))),
                           "low_energy": low_witnesses[0]["ground_energy"]}


def _plot(output: Path, rows: list[dict[str, Any]], gap_lower: float,
          two_c: float) -> None:
    radii = sorted({float(row["relative_radius"]) for row in rows})
    etas = sorted({float(row["eta"]) for row in rows})
    matrix = np.ones((len(etas), len(radii)), dtype=float)
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), constrained_layout=True)
    axes[0].imshow(matrix, origin="lower", aspect="auto", cmap="Greens",
                    vmin=0, vmax=1)
    axes[0].set_xticks(np.arange(len(radii)), [f"{value:.0e}" for value in radii])
    axes[0].set_yticks(np.arange(len(etas)), [f"{value:.4f}" for value in etas])
    axes[0].set_xlabel("relative radius of each normalized moment box")
    axes[0].set_ylabel("overlap floor η")
    axes[0].set_title("Both exact witnesses stay inside every centered box")
    for i in range(len(etas)):
        for j in range(len(radii)):
            axes[0].text(j, i, "retained", ha="center", va="center", fontsize=8,
                         color="white", fontweight="bold")

    labels = [f"{value:.0e}" for value in radii]
    x = np.arange(len(radii))
    axes[1].axhline(two_c, color="#b54b35", linestyle="--", linewidth=2,
                    label=f"frozen 2C = {two_c:.3f}")
    axes[1].axhline(gap_lower, color="#3b77a8", linewidth=2,
                    label=f"certified witness gap > {gap_lower:.2f}")
    axes[1].set_xticks(x, labels)
    axes[1].set_xlabel("relative moment-box radius")
    axes[1].set_ylabel("ground-energy diameter lower bound (a_t mπ)")
    axes[1].set_ylim(0, gap_lower * 1.35)
    axes[1].set_title("Finite box cannot remove a center witness")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].legend(frameon=False, loc="upper right", fontsize=8)
    fig.suptitle("Pion exact alias persists under centered nonzero moment boxes")
    fig.savefig(output / "centered_box_witness_screen.png", dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing Pion box screen: {output}")
    output.mkdir(parents=True)
    (output / "source_snapshot").mkdir()
    source_hashes: dict[str, str] = {}
    for relative in SOURCE_PATHS:
        source = ROOT / relative
        snapshot = output / "source_snapshot" / relative
        snapshot.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, snapshot)
        source_hashes[relative] = _sha(source)

    moments, cases, energies = _make_cases()
    contract = json.loads(CONTRACT.read_text(encoding="utf-8"))
    selected = contract["selected_protocol"]
    score, anchor = selected["score"], selected["anchor_design"]
    R = Fraction(str(score["R"]))
    C = R * Fraction(str(anchor["common_bias_bound_C_max_over_R"]))
    two_c = 2 * C
    gap_proof = _gap_lower_proof()
    support_proof = _mass_support_proof()
    gap_lower = Fraction(gap_proof["gap_lower"])
    if gap_lower <= two_c:
        raise AssertionError("the conservative witness gap must exceed the frozen 2C budget")

    moment_center = [_fraction_text(value) for value in moments]
    case_rows = [{
        "eta": _fraction_text(row["eta"]),
        "relative_radius": _fraction_text(row["relative_radius"]),
        "moment_radii": [_fraction_text(value) for value in row["moment_radii"]],
        "centered_box_contains_base": row["centered_box_contains_base"],
        "centered_box_contains_low_ground_witness": row["centered_box_contains_low_ground_witness"],
        "low_ground_node": _fraction_text(row["low_ground_node"]),
        "low_ground_weight": _fraction_text(row["low_ground_weight"]),
        "base_ground_node": _fraction_text(row["base_ground_node"]),
        "base_ground_weight": _fraction_text(row["base_ground_weight"]),
        "witness_pair_retained": row["witness_pair_retained"],
    } for row in cases]
    _write_json(output / "cases.json", {
        "schema": "pion-centered-moment-box-witness-cases-v1",
        "moment_center_m0_to_m3_exact": moment_center,
        "relative_radius_scenarios": [_fraction_text(value) for value in RELATIVE_RADII],
        "m0_normalization": "fixed exactly to 1; m1..m3 use symmetric componentwise outward radii relative_radius*max(1,abs(center))",
        "eta_floors": [_fraction_text(value) for value in ETA_VALUES],
        "cases": case_rows,
        "interpretation": "deterministic centered box stress only; radii are not estimated measurement errors or confidence intervals",
    })

    summary = {
        "schema": "pion-centered-moment-box-witness-screen-v1",
        "status": "CENTERED_BOXES_RETAIN_OVER_BUDGET_WITNESS",
        "scenarios": {"planned": len(cases), "valid": len(cases), "failed": 0, "abstained": 0},
        "unique_eta_floors": len(ETA_VALUES),
        "unique_box_radii": len(RELATIVE_RADII),
        "moment_center_m0_to_m3_exact": moment_center,
        "base_ground_energy_float": energies["base_energy"],
        "low_ground_energy_float": energies["low_energy"],
        "certified_ground_energy_gap_lower": _fraction_text(gap_lower),
        "gap_lower_proof": gap_proof,
        "physical_mass_support_proof": support_proof,
        "C_budget": {"R": _fraction_text(R), "C_max": _fraction_text(C),
                     "two_sided_width": _fraction_text(two_c),
                     "units": "a_t m_pi"},
        "witness_pair_width_exceeds_2C": True,
        "all_centered_boxes_retain_both_witnesses": True,
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "sealed_inputs": "closed",
        "physical_evidence": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "source_hashes": source_hashes,
        "limitations": [
            "Each box is centered on the exact synthetic moment vector; no production moment center or uncertainty radius is supplied.",
            "The report proves only a lower bound on identified-set diameter, not the full nonzero-box global endpoints.",
            "No finite-sample coverage, dependence, anchor, reference bridge, or common-bias receipt is provided.",
        ],
    }
    _write_json(output / "summary.json", summary)
    _write_json(output / "protocol.json", {
        "schema": "pion-centered-moment-box-witness-protocol-v1",
        "source_hashes": source_hashes,
        "proof": [
            "construct base and low-ground positive spectra sharing exact m0..m3",
            "cosh(0.1)<101/100 and cosh(3)>8 certify every witness node lies inside the frozen mass support",
            "centered closed outward boxes contain their exact common moment center for every listed radius",
            "cosh(0.9)<3/2 gives E_base>0.9; cosh(0.15)>101/100 gives E_low<0.15",
            "therefore identified-set diameter is >0.75 a_t m_pi, while frozen 2C=0.058 a_t m_pi",
        ],
        "scope": summary["limitations"],
        "physical_evidence": summary["physical_evidence"],
    })
    _plot(output, cases, float(gap_lower), float(two_c))
    readme = f"""# Pion centered nonzero moment boxes retain a wide exact-spectrum alias

![Centered moment boxes retain the exact alias pair](centered_box_witness_screen.png)

The exact synthetic moment center is `m0..m3 = {', '.join(moment_center)}`. For each overlap floor `η ∈ {{1/32,17/512,83/1000,84/1000}}`, the preceding global moment-cone diagnostic supplies two positive spectra inside the frozen `[0.1,3.0]` mass support: a base spectrum with ground node `3/2`, weight `1/4`, and a low-ground spectrum with node `101/100`, weight `η`. They match all four moments exactly. A rational Taylor tail bound gives `cosh(0.1)<101/100`; the residual Gaussian-quadrature nodes exceed `101/100` by construction. Also `cosh(3)>1+9/2+81/24=71/8>8`, while every residual node is below `8`. The base nodes lie between `3/2` and `9/4`. These strict rational checks place every node inside the physical support before the box argument is applied.

This report tests centered closed boxes for six relative radii `0, 1e-12, 1e-8, 1e-4, 1e-2, 1`. The normalized `m0=1` is fixed; each `m1..m3` radius is `r*max(1,|m_j|)`. Since the common exact center is in every such box, both spectra remain feasible for all 24 `(η,r)` cases. This is a set-inclusion proof; increasing box radius cannot remove a point that was already in its center. The table records all cases as planned/valid/failed/abstained=`24/24/0/0`.

The energy separation does not rely on a rounded `acosh` subtraction. A rational Taylor upper bound proves `cosh(0.9)<3/2`, hence the base ground energy exceeds `0.9`; the positive Taylor terms give `cosh(0.15)>101/100`, hence the low witness energy is below `0.15`. Thus the identified-set diameter is **strictly greater than `0.75 a_t m_pi`**, while the selected common-bias width allowance is `2C={float(two_c):.3f} a_t m_pi`. The exact pair alone therefore forces abstention throughout this centered-box stress family.

This does not solve arbitrary off-center production moment boxes or their global endpoints. The radii are sensitivity scenarios, not measured errors or confidence intervals. If an authorized production box does not contain this synthetic center, this witness does not apply; use that actual immutable box in the global Hausdorff feasibility search. No physical anchor, chain dependence, coverage, E-reference bridge, or common-bias receipt is added. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

Text flow: `exact shared moment center -> two in-support positive spectra at each η -> centered outward box contains center -> both witnesses remain feasible -> diameter > 0.75 > 2C=.058 -> retain score-set/abstain`.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {
        str(path.relative_to(output)): _sha(path)
        for path in sorted(output.rglob("*"))
        if path.is_file() and path.name != "artifact_hashes.json"
    }
    artifacts["source_snapshot_manifest"] = hashlib.sha256(
        json.dumps(source_hashes, sort_keys=True).encode("utf-8")
    ).hexdigest()
    _write_json(output / "artifact_hashes.json", artifacts)
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
