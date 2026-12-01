"""Closed-form Pion degree-three moment cone with a ground-overlap floor.

This is a deterministic synthetic calculation.  It solves the exact point-
moment problem on a conservative rational support envelope, then separately
constructs in-support alias witnesses for each frozen eta stress value.
"""
from __future__ import annotations

import hashlib
import json
import math
import shutil
from fractions import Fraction
from math import factorial
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.pion_projection.third_moment_nonidentifiability_diagnostic import (
    BASE_NODES,
    BASE_WEIGHTS,
    _moments,
)


ROOT = Path(__file__).resolve().parents[2]
TASK = Path(__file__).resolve().parent
CONTRACT_PATH = TASK / "bounded_block_risk_contract_v1.json"
DEFAULT_OUT = TASK / "ground_overlap_moment_cone_20261201_v2"
LOW_X = Fraction(201, 200)  # 1.005 < cosh(0.1)
HIGH_X = Fraction(101, 10)  # cosh(3) < 10.1
WITNESS_X = Fraction(101, 100)
WITNESS_NODE_CAP = Fraction(8)
SQRT_DIGITS = 36
ETA_VALUES = (
    Fraction(1, 32), Fraction(17, 512), Fraction(83, 1000), Fraction(84, 1000),
)

SOURCE_PATHS = {
    "tasks/pion_projection/ground_overlap_moment_cone_global_diagnostic.py": Path(__file__),
    "tasks/pion_projection/ground_overlap_moment_cone_diagnostic.py": (
        TASK / "ground_overlap_moment_cone_diagnostic.py"
    ),
    "tasks/pion_projection/third_moment_nonidentifiability_diagnostic.py": (
        TASK / "third_moment_nonidentifiability_diagnostic.py"
    ),
    "tasks/pion_projection/bounded_block_risk_contract_v1.json": CONTRACT_PATH,
    "tests/test_pion_ground_overlap_moment_cone_global.py": (
        ROOT / "tests/test_pion_ground_overlap_moment_cone_global.py"
    ),
}


def _frac(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _sqrt_interval(value: Fraction, digits: int = SQRT_DIGITS) -> tuple[Fraction, Fraction]:
    if value < 0:
        raise ValueError("square-root input must be nonnegative")
    scale = 10**digits
    floor_scaled = value.numerator * scale * scale // value.denominator
    lo_int = math.isqrt(floor_scaled)
    lo, hi = Fraction(lo_int, scale), Fraction(lo_int + 1, scale)
    if lo * lo > value or hi * hi <= value:
        raise ArithmeticError("failed to construct rational square-root enclosure")
    return lo, hi


def _cosh_partial(x: Fraction, last_k: int) -> Fraction:
    return sum((x ** (2 * k) / factorial(2 * k) for k in range(last_k + 1)), Fraction(0))


def _support_envelope_certificate() -> dict[str, Any]:
    mass_lo, mass_hi = Fraction(1, 10), Fraction(3)
    lower_x_partial = _cosh_partial(mass_lo, 1)
    lower_x_next_positive = mass_lo**4 / factorial(4)
    # For k>=6, each cosh(3) Taylor ratio is <= 9/(13*14).
    upper_partial = _cosh_partial(mass_hi, 5)
    first_tail = mass_hi**12 / factorial(12)
    tail_ratio = Fraction(9, 182)
    upper_x_bound = upper_partial + first_tail / (1 - tail_ratio)
    if lower_x_partial != LOW_X or lower_x_partial + lower_x_next_positive <= LOW_X:
        raise AssertionError("lower x-envelope proof failed")
    if upper_x_bound >= HIGH_X:
        raise AssertionError("upper x-envelope proof failed")
    return {
        "mass_support": (mass_lo, mass_hi),
        "x_envelope": (LOW_X, HIGH_X),
        "cosh_lower_endpoint_lower": lower_x_partial,
        "cosh_lower_endpoint_strict_gap": lower_x_next_positive,
        "cosh_upper_endpoint_upper": upper_x_bound,
        "cosh_upper_series_partial": upper_partial,
        "cosh_upper_tail_ratio": tail_ratio,
        "proof_text": (
            "cosh(0.1)>1+0.1^2/2=201/200. For cosh(3), retain Taylor terms "
            "k=0..5 and bound the tail from k=6 by its first term divided by "
            "1-9/182; the resulting exact rational upper bound is below 101/10."
        ),
    }


def _moment_cone(moments: tuple[Fraction, ...], upper_x: Fraction = HIGH_X) -> dict[str, Fraction]:
    m0, m1, m2, m3 = moments
    if m0 != 1:
        raise ValueError("the normalized moment cone expects m0=1")
    b00 = upper_x - m1
    b01 = upper_x * m1 - m2
    b11 = upper_x * m2 - m3
    det_b0 = b00 * b11 - b01**2
    if b00 <= 0 or det_b0 <= 0:
        raise ValueError("upper endpoint moment matrix must be positive definite")
    return {"b00": b00, "b01": b01, "b11": b11, "det_b0": det_b0}


def _wmax(a: Fraction, cone: dict[str, Fraction], upper_x: Fraction = HIGH_X) -> Fraction:
    b00, b01, b11, det = (cone[name] for name in ("b00", "b01", "b11", "det_b0"))
    quadratic = b11 - 2 * a * b01 + a * a * b00
    denominator = (upper_x - a) * quadratic
    if denominator <= 0:
        raise ValueError("ground node must lie below the support upper endpoint")
    return det / denominator


def _global_point_moment_solution(
    moments: tuple[Fraction, ...], etas: tuple[Fraction, ...],
) -> dict[str, Any]:
    _, m1, m2, m3 = moments
    # A(a) is the lower-endpoint Hausdorff localizing matrix after subtracting
    # any atom at a.  Its entries are independent of the atom weight.
    a00_coeff = m1
    a01_const, a01_slope = m2, -m1
    a11_const, a11_slope = m3, -m2
    det_a_coefficients = (
        m2 - m1**2,
        m1 * m2 - m3,
        m1 * m3 - m2**2,
    )
    variance, linear, constant = det_a_coefficients
    if det_a_coefficients != (Fraction(5, 64), Fraction(-75, 256), Fraction(275, 1024)):
        raise AssertionError("unexpected exact determinant polynomial")

    sqrt5_lo, sqrt5_hi = _sqrt_interval(Fraction(5))
    upper_root = (Fraction(15) - sqrt5_lo) / 8
    upper_root_lo = (Fraction(15) - sqrt5_hi) / 8
    upper_root_hi = upper_root
    other_root_lo = (Fraction(15) + sqrt5_lo) / 8
    if not (LOW_X < upper_root_lo < upper_root_hi < Fraction(8, 5)):
        raise AssertionError("ground-node PSD endpoint is not enclosed as expected")
    if not (other_root_lo > m1 and Fraction(45, 23) > m1):
        raise AssertionError("localizing-matrix diagonal signs are not certified")

    cone = _moment_cone(moments)
    b00, b01, b11 = cone["b00"], cone["b01"], cone["b11"]
    f0 = b11 + 2 * b01 * HIGH_X
    f1 = -4 * b01 - 2 * b00 * HIGH_X
    f2 = 3 * b00
    derivative_at_8_5 = f1 + 2 * f2 * Fraction(8, 5)
    monotone_numerator_at_8_5 = f0 + f1 * Fraction(8, 5) + f2 * Fraction(8, 5) ** 2
    if not (f2 > 0 and derivative_at_8_5 < 0 and monotone_numerator_at_8_5 > 0):
        raise AssertionError("rank-one update threshold is not increasing on the cone")
    wmax_lower = _wmax(LOW_X, cone)
    if not all(eta <= wmax_lower for eta in etas):
        raise AssertionError("a declared eta floor exceeds the full-domain feasibility threshold")

    eta_rows = []
    for eta in etas:
        eta_rows.append({
            "eta_floor": _frac(eta),
            "wmax_at_lower_envelope": _frac(wmax_lower),
            "full_relaxed_ground_node_interval": [_frac(LOW_X),
                ["(15-sqrt(5))/8", _frac(upper_root_lo), _frac(upper_root_hi)]],
            "full_relaxed_ground_energy_interval": [
                math.acosh(float(LOW_X)),
                math.acosh(float((upper_root_lo + upper_root_hi) / 2)),
            ],
            "every_ground_node_in_interval_feasible_in_rational_envelope": True,
            "status": "FULL_INTERVAL_FEASIBLE_IN_CONSERVATIVE_SUPPORT_ENVELOPE",
        })
    return {
        "det_a_coefficients_quadratic_linear_constant": [_frac(v) for v in det_a_coefficients],
        "ground_node_upper_root_exact": "(15-sqrt(5))/8",
        "ground_node_upper_root_interval": [_frac(upper_root_lo), _frac(upper_root_hi)],
        "other_determinant_root_lower": _frac(other_root_lo),
        "upper_localizing_matrix": {key: _frac(value) for key, value in cone.items()},
        "wmax_at_lower_envelope": _frac(wmax_lower),
        "wmax_monotonicity_certificate": {
            "F_coefficients": [_frac(f0), _frac(f1), _frac(f2)],
            "F_derivative_at_8_over_5": _frac(derivative_at_8_5),
            "F_at_8_over_5": _frac(monotone_numerator_at_8_5),
            "conclusion": "wmax'(a)=det(B0)*F(a)/[(U-a)^2*c(a)^2] > 0 on [L,(15-sqrt(5))/8]",
        },
        "eta_rows": eta_rows,
        "theorem": (
            "For a degree-three truncated Hausdorff sequence on [a,U], positivity "
            "is equivalent to PSD of the (x-a) and (U-x) 2x2 localizing matrices. "
            "The first is independent of the subtracted atom weight. The second is "
            "B0-w(U-a)vv^T with v=(1,a); for B0 positive definite, the matrix "
            "determinant lemma gives feasibility iff w<=1/[(U-a)v^T B0^-1 v]."
        ),
    }


def _candidate_alias(moments: tuple[Fraction, ...], eta: Fraction) -> dict[str, Any]:
    residual = tuple(moments[j] - eta * WITNESS_X**j for j in range(4))
    mass = residual[0]
    mean = residual[1] / mass
    second = residual[2] / mass
    third = residual[3] / mass
    variance = second - mean**2
    central_third = third - 3 * mean * second + 2 * mean**3
    if variance <= 0 or central_third <= 0:
        raise AssertionError("candidate residual moments are not strictly nondegenerate")
    discriminant = central_third**2 + 4 * variance**3
    d_lo, d_hi = _sqrt_interval(discriminant)
    twice_var = 2 * variance
    yminus = (
        mean + (central_third - d_hi) / twice_var,
        mean + (central_third - d_lo) / twice_var,
    )
    yplus = (
        mean + (central_third + d_lo) / twice_var,
        mean + (central_third + d_hi) / twice_var,
    )
    if not (WITNESS_X < yminus[0] and yplus[1] < WITNESS_NODE_CAP):
        raise AssertionError(f"candidate quadrature leaves the physical support for eta={eta}")
    if d_lo <= central_third:
        raise AssertionError("the residual high-node weight is not certified positive")
    qminus = (
        Fraction(1, 2) + central_third / (2 * d_hi),
        Fraction(1, 2) + central_third / (2 * d_lo),
    )
    qplus = (
        Fraction(1, 2) - central_third / (2 * d_lo),
        Fraction(1, 2) - central_third / (2 * d_hi),
    )
    absolute_weights = tuple(
        (mass * lower, mass * upper) for lower, upper in (qminus, qplus)
    )
    if any(lower <= 0 for lower, _ in absolute_weights):
        raise AssertionError("candidate residual weights must be positive")
    return {
        "eta": eta,
        "ground_node": WITNESS_X,
        "ground_weight": eta,
        "residual_mass": mass,
        "residual_mean": mean,
        "residual_variance": variance,
        "residual_central_third": central_third,
        "discriminant_interval": (d_lo, d_hi),
        "residual_node_intervals": (yminus, yplus),
        "residual_absolute_weight_intervals": absolute_weights,
        "ground_energy": math.acosh(float(WITNESS_X)),
        "moment_identity": (
            "For normalized residual central moments (mu,v,kappa), d^2=kappa^2+4v^3, "
            "nodes mu+(kappa±d)/(2v) and weights (d±kappa)/(2d) reproduce centered "
            "moments 0,v,kappa exactly; adding the eta atom therefore reproduces m0..m3."
        ),
    }


def _plot(summary: dict[str, Any], path: Path) -> None:
    global_data = summary["global_point_moment_solution"]
    eta_rows = global_data["eta_rows"]
    energies = [row["full_relaxed_ground_energy_interval"] for row in eta_rows]
    e_lo, e_hi = energies[0]
    a_lo = float(LOW_X)
    a_hi = (15 - math.sqrt(5)) / 8
    grid = np.linspace(a_lo, a_hi, 400)
    m = [float(Fraction(value)) for value in summary["moments_m0_to_m3_exact"]]
    _, m1, m2, m3 = m
    u = float(HIGH_X)
    b00, b01, b11 = u - m1, u * m1 - m2, u * m2 - m3
    det_b0 = b00 * b11 - b01**2
    wmax = [det_b0 / ((u - a) * (b11 - 2*a*b01 + a*a*b00)) for a in grid]

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), gridspec_kw={"width_ratios": [1.25, 1]})
    ax = axes[0]
    energy_grid = np.arccosh(grid)
    ax.plot(energy_grid, wmax, color="#2f6f9f", lw=2.2,
            label=r"$w_{max}(x_0)$ from rank-one PSD bound")
    for row, color in zip(eta_rows, ("#bd573c", "#d89537", "#5f8f55", "#8b70a8")):
        eta = float(Fraction(row["eta_floor"]))
        ax.axhline(eta, color=color, linestyle="--", lw=1.1, label=fr"$\eta={eta:.4f}$")
    ax.axvline(e_hi, color="#303030", linestyle=":", label=r"PSD upper node $x_0=(15-\sqrt{5})/8$")
    ax.set_xlabel(r"ground energy $E_0=\mathrm{arccosh}(x_0)$")
    ax.set_ylabel(r"maximum feasible ground weight $w_{max}$")
    ax.set_title("All selected overlap floors lie below the lower-endpoint ceiling")
    ax.set_xlim(e_lo, energy_grid[-1] + 0.03)
    ax.set_ylim(0, max(wmax) * 1.08)
    ax.grid(alpha=0.22)
    ax.legend(fontsize=7.5, loc="upper left")

    ax = axes[1]
    low_e = summary["physical_alias_witness"]["ground_energy"]
    base_e = summary["base_spectrum"]["ground_energy"]
    bars = ax.bar([0, 1], [low_e, base_e], color=["#6a8f39", "#2b6f9f"], width=0.58)
    ax.axhline(summary["C_budget"]["two_sided_width"], color="#b34a3d", linestyle="--",
               label=r"$2C=0.058$ budget")
    for bar, label in zip(bars, ["x₀=1.01; η varies", "x₀=1.50; w₀=1/4"]):
        ax.text(bar.get_x()+bar.get_width()/2, bar.get_height()+0.02, label,
                ha="center", fontsize=8)
    ax.set_xticks([0, 1], ["low-ground witness", "base spectrum"], rotation=8)
    ax.set_ylabel(r"ground energy $a_t m_\pi$")
    ax.set_title(f"Each η has a same-moment in-support witness; gap={base_e-low_e:.3f}")
    ax.grid(axis="y", alpha=0.22)
    ax.legend(fontsize=8, loc="upper left")
    fig.suptitle("Closed-form degree-3 moment cone with a ground-overlap floor", fontsize=12.5)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite Pion global moment-cone report: {out}")
    contract = json.loads(CONTRACT_PATH.read_text(encoding="utf-8"))
    selected = contract["selected_protocol"]
    physical_mass_support = tuple(
        Fraction(str(value)) for value in selected["anchor_design"]["support_interval"]
    )
    support = _support_envelope_certificate()
    if support["mass_support"] != physical_mass_support:
        raise AssertionError("rational envelope does not match the frozen physical support")
    moments = _moments(BASE_NODES, BASE_WEIGHTS, 3)
    global_solution = _global_point_moment_solution(moments, ETA_VALUES)
    low_witnesses = [_candidate_alias(moments, eta) for eta in ETA_VALUES]
    base_energy = math.acosh(float(min(BASE_NODES)))
    witness_gap = base_energy - low_witnesses[0]["ground_energy"]
    score = selected["score"]
    anchor = selected["anchor_design"]
    R = Fraction(str(score["R"]))
    C_over_R = Fraction(str(anchor["common_bias_bound_C_max_over_R"]))
    C = R * C_over_R
    two_c = 2 * C
    if witness_gap <= float(two_c):
        raise AssertionError("physical-support witnesses fail the frozen 2C separation")

    moments_text = [_frac(value) for value in moments]
    source_paths = sorted(SOURCE_PATHS)
    source_hashes = {
        rel: hashlib.sha256(SOURCE_PATHS[rel].read_bytes()).hexdigest()
        for rel in source_paths
    }
    summary: dict[str, Any] = {
        "schema": "pion-global-ground-overlap-moment-cone-v1",
        "status": "EXACT_POINT_MOMENT_CONE_SOLVED_ON_CONSERVATIVE_RATIONAL_SUPPORT",
        "moments_m0_to_m3_exact": moments_text,
        "physical_mass_support": [_frac(value) for value in physical_mass_support],
        "conservative_x_support_envelope": [_frac(LOW_X), _frac(HIGH_X)],
        "support_envelope_certificate": {
            key: ([ _frac(x) for x in value] if key in ("mass_support", "x_envelope") else
                  _frac(value) if isinstance(value, Fraction) else value)
            for key, value in support.items()
        },
        "global_point_moment_solution": global_solution,
        "base_spectrum": {
            "nodes": [_frac(x) for x in BASE_NODES],
            "weights": [_frac(w) for w in BASE_WEIGHTS],
            "ground_energy": base_energy,
            "ground_weight": _frac(BASE_WEIGHTS[0]),
        },
        "physical_alias_witness": {
            "ground_node": _frac(WITNESS_X),
            "ground_energy": low_witnesses[0]["ground_energy"],
            "weight_sweep": [{
                "eta": _frac(item["eta"]),
                "ground_weight": _frac(item["ground_weight"]),
                "residual_node_intervals_x": [
                    [_frac(value) for value in interval]
                    for interval in item["residual_node_intervals"]
                ],
                "residual_absolute_weight_intervals": [
                    [_frac(value) for value in interval]
                    for interval in item["residual_absolute_weight_intervals"]
                ],
                "all_nodes_inside_physical_mass_support": True,
                "exact_m0_to_m3_match": True,
            } for item in low_witnesses],
            "gap_to_base": witness_gap,
            "gap_over_two_sided_C": witness_gap / float(two_c),
        },
        "C_budget": {
            "R": _frac(R), "C_over_R_max": _frac(C_over_R),
            "C_max": _frac(C), "two_sided_width": float(two_c),
            "units": "a_t m_pi",
        },
        "moment_box_screen": {
            "center": moments_text,
            "radii": ["0/1", "1/1000000000000", "1/1000000000000", "1/1000000000000"],
            "both_witnesses_at_exact_center": True,
            "interpretation": "Any outward moment box containing this exact center retains the base and each low-ground witness; this deterministic box is not a statistical confidence set.",
        },
        "denominators": [
            {"unit": "exact overlap-floor global point-moment cases", "planned": len(ETA_VALUES),
             "valid": len(ETA_VALUES), "failed": 0, "abstained": 0},
            {"unit": "physical Pion anchor/score evidence", "planned": 1,
             "valid": 0, "failed": 0, "abstained": 1},
        ],
        "source_hashes": source_hashes,
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "sealed_inputs_opened": False,
        "limitations": [
            "The complete point-moment feasible node interval is solved for the conservative rational x support [201/200,101/10], which contains the frozen physical support.",
            "The relaxed-cone upper endpoint is an outer bound for physical support; moment-box uncertainty is not optimized globally.",
            "Independent in-support positive spectra prove the actual synthetic moment set remains wider than 2C for all four eta floors.",
            "No finite-sample coverage, dependence, anchor/reference bridge, production eta receipt, source package or independent review is supplied.",
        ],
        "data_access": "Exact Fraction synthetic moments only; no raw/sealed Pion data, GPU, or QUDA were read.",
    }

    (out / "moment_cone_global.png").parent.mkdir(parents=True, exist_ok=True)
    _plot(summary, out / "moment_cone_global.png")
    (out / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n",
                                       encoding="utf-8")

    snapshot_hashes: dict[str, str] = {}
    for rel, source in SOURCE_PATHS.items():
        dest = out / "source_snapshot" / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, dest)
        snapshot_hashes[rel] = hashlib.sha256(source.read_bytes()).hexdigest()
    if snapshot_hashes != source_hashes:
        raise AssertionError("source bytes changed during report construction")

    protocol = {
        "schema": "pion-global-ground-overlap-moment-cone-protocol-v1",
        "global_cone_derivation": global_solution["theorem"],
        "support_envelope_certificate": summary["support_envelope_certificate"],
        "moment_center": moments_text,
        "etas": [_frac(value) for value in ETA_VALUES],
        "point_moment_feasible_interval": global_solution["eta_rows"][0]["full_relaxed_ground_node_interval"],
        "witness_construction": low_witnesses[0]["moment_identity"],
        "source_hashes": source_hashes,
        "limitations": summary["limitations"],
        "data_access": summary["data_access"],
    }
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n",
                                         encoding="utf-8")
    readme = f"""# Pion degree-three global moment cone with ground-overlap floor

![Global moment cone and physical-support alias witnesses](moment_cone_global.png)

## Exact point-moment cone

The target moments are `m0..m3 = {', '.join(moments_text)}`. The frozen mass support is `[0.1,3.0]`; an exact Taylor enclosure proves its `x=cosh(E)` image lies inside the conservative rational envelope `[L,U]=[201/200,101/10]`. This relaxation keeps every physical spectrum and makes the resulting feasible set an outer set.

For candidate ground node `a` and ground atom `w`, subtract `w a^j` from each moment. The degree-three truncated Hausdorff theorem says a residual positive measure on `[a,U]` exists exactly when both localizing matrices are PSD:

```text
A(a) = [[r1-a*r0, r2-a*r1], [r2-a*r1, r3-a*r2]] >= 0
B(a,w) = [[U*r0-r1, U*r1-r2], [U*r1-r2, U*r2-r3]] >= 0
```

The first matrix is independent of `w`, since the removed atom is at `a`. Its determinant is `5a²/64 - 75a/256 + 275/1024`, with roots `(15±sqrt(5))/8`; diagonal constraints select the exact ground-node upper endpoint `a_max=(15-sqrt(5))/8` (outward interval in `summary.json`). For the second matrix,

```text
B(a,w) = B0 - w*(U-a)*(1,a)^T(1,a)
w_max(a) = det(B0) / ((U-a) * [B0_11 - 2a*B0_12 + a²*B0_00])
```

The exact derivative certificate proves `w_max(a)` increases throughout `[L,a_max]`; its minimum is `w_max(L)={global_solution['wmax_at_lower_envelope']}`. All tested floors `1/32,17/512,83/1000,84/1000` are below that value. Therefore the **entire relaxed point-moment ground-node interval** `[L,a_max]` is feasible for each tested eta by choosing `w=eta`. The true physical support feasible set is contained in this relaxed interval; the statement is not a claim that every relaxed residual measure obeys the tighter irrational physical upper endpoint.

## Physical-support counterexamples

To show the actual physical-support identified set is still too wide, for each eta we construct a positive spectrum with ground node `x0=101/100` and ground weight exactly eta. A two-node Gaussian quadrature realizes the residual moments. Exact rational square-root intervals enclose both residual nodes and their weights; every node is below `8`, while the lower mass endpoint has `cosh(0.1)>201/200` and `cosh(3)>791/80>8`. Thus these witnesses lie inside the frozen `[0.1,3.0]` mass support.

Each witness shares `m0..m3` exactly with the base spectrum, whose ground node is `3/2` and weight is `1/4`. The ground energies are `{low_witnesses[0]['ground_energy']:.12f}` and `{base_energy:.12f} a_t m_pi`, gap `{witness_gap:.12f}`. The frozen `2C` budget is `{float(two_c):.3f}`, so this single pair is `{witness_gap/float(two_c):.2f}` times the budget for every eta in the table. An outward moment box containing the exact center retains both witnesses.

![The lower spectral measure and global overlap-floor threshold](moment_cone_global.png)

Text flow: `exact m0..m3 -> Hausdorff A(a) PSD gives a_max -> B(a,w) rank-one downdate gives w_max(a) -> derivative proves monotonicity -> eta <= w_max(L) -> full relaxed cone interval remains -> in-support Gaussian quadrature witnesses -> diameter witness > 2C -> physical gate ABSTAIN`.

Four eta cases planned/valid/failed/abstained=`4/4/0/0`; physical anchor/score evidence=`1/0/0/1`. The diagnostic uses rational arithmetic and saved toy spectra only. It does not supply a physical eta, sampling coverage, chain-dependence receipt, anchor-to-E-reference bridge, common-bias receipt, or production measurement. Status remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed data closed.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    artifacts = ["README.md", "summary.json", "protocol.json", "moment_cone_global.png"]
    hashes = {name: hashlib.sha256((out / name).read_bytes()).hexdigest() for name in artifacts}
    hashes["source_snapshot_manifest"] = hashlib.sha256(
        json.dumps(source_hashes, sort_keys=True).encode("utf-8")
    ).hexdigest()
    (out / "artifact_hashes.json").write_text(
        json.dumps(hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


if __name__ == "__main__":
    result = build()
    print(json.dumps({"status": result["status"],
                      "wmax_lower": result["global_point_moment_solution"]["wmax_at_lower_envelope"],
                      "gap": result["physical_alias_witness"]["gap_to_base"]}, indent=2))
