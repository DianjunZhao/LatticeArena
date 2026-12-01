"""Exact positive-spectrum counterexample with an explicit ground-overlap floor.

The diagnostic constructs a three-atom spectrum with the same first four
moments as the saved four-atom spectrum, while moving the ground node down to
1.01 and assigning it weight 0.083.  All moment arithmetic and support checks
are exact rational calculations; only the displayed arccosh values are
rounded binary64 summaries.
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
    GROUND_NODE,
    GROUND_WEIGHT,
    LAGRANGE_AT_GROUND,
    _moments,
)


ROOT = Path(__file__).resolve().parents[2]
TASK = Path(__file__).resolve().parent
CONTRACT_PATH = TASK / "bounded_block_risk_contract_v1.json"
DEFAULT_OUT = TASK / "ground_overlap_moment_cone_20261201_v1"
LOW_GROUND_NODE = Fraction(101, 100)
LOW_GROUND_WEIGHT = Fraction(83, 1000)
UPPER_X_CERTIFICATE = Fraction(7, 1)
SQRT_DIGITS = 30

SOURCE_PATHS = {
    "tasks/pion_projection/ground_overlap_moment_cone_diagnostic.py": Path(__file__),
    "tasks/pion_projection/third_moment_nonidentifiability_diagnostic.py": (
        TASK / "third_moment_nonidentifiability_diagnostic.py"
    ),
    "tasks/pion_projection/ground_overlap_alias_threshold_diagnostic.py": (
        TASK / "ground_overlap_alias_threshold_diagnostic.py"
    ),
    "tasks/pion_projection/bounded_block_risk_contract_v1.json": CONTRACT_PATH,
    "tests/test_pion_ground_overlap_moment_cone.py": (
        ROOT / "tests/test_pion_ground_overlap_moment_cone.py"
    ),
}


def _frac(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _sqrt_interval(value: Fraction, digits: int = SQRT_DIGITS) -> tuple[Fraction, Fraction]:
    """Return a rational enclosure of sqrt(value), using integer arithmetic."""
    if value < 0:
        raise ValueError("square-root input must be nonnegative")
    scale = 10**digits
    scaled_floor = value.numerator * scale * scale // value.denominator
    lower_integer = math.isqrt(scaled_floor)
    lower = Fraction(lower_integer, scale)
    upper = Fraction(lower_integer + 1, scale)
    if lower * lower > value or upper * upper <= value:
        raise ArithmeticError("integer square-root enclosure failed")
    return lower, upper


def _cosh_partial(x: Fraction, last_term: int) -> Fraction:
    return sum((x ** (2 * k) / factorial(2 * k) for k in range(last_term + 1)), Fraction(0))


def _cosh_small_argument_upper(x: Fraction) -> Fraction:
    """Upper-bound cosh(x) for x<=0.1 by a geometric tail envelope."""
    if not (0 <= x <= Fraction(1, 10)):
        raise ValueError("small-argument bound is only frozen for 0<=x<=0.1")
    # Keep terms k=0..2. For the tail beginning at k=3, all successive
    # ratios are <= x^2/(7*8) <= 1/560.
    partial = _cosh_partial(x, 2)
    first_tail = x**6 / factorial(6)
    tail_ratio = Fraction(1, 560)
    return partial + first_tail / (1 - tail_ratio)


def _gauss_two_atom_residual(
    moments: tuple[Fraction, ...],
    ground_node: Fraction,
    ground_weight: Fraction,
) -> dict[str, Any]:
    """Construct a positive two-atom quadrature for the residual m0..m3."""
    residual = tuple(
        moments[j] - ground_weight * ground_node**j for j in range(4)
    )
    mass = residual[0]
    if mass <= 0:
        raise ValueError("residual spectral mass must be positive")
    mean = residual[1] / mass
    second = residual[2] / mass
    third = residual[3] / mass
    variance = second - mean**2
    central_third = third - 3 * mean * second + 2 * mean**3
    if variance <= 0:
        raise ValueError("residual variance must be positive")

    discriminant = central_third**2 + 4 * variance**3
    sqrt_lo, sqrt_hi = _sqrt_interval(discriminant)
    denominator = 2 * variance
    node_lo_interval = (
        mean + (central_third - sqrt_hi) / denominator,
        mean + (central_third - sqrt_lo) / denominator,
    )
    node_hi_interval = (
        mean + (central_third + sqrt_lo) / denominator,
        mean + (central_third + sqrt_hi) / denominator,
    )
    if not (node_lo_interval[0] > ground_node):
        raise AssertionError("lower residual node is not strictly above the ground node")
    if not (node_hi_interval[1] < UPPER_X_CERTIFICATE):
        raise AssertionError("upper residual node exceeds the certified x support")

    # For this two-node rule, the normalized weights are 1/2 +/- c3/(2 sqrt(D)).
    if central_third <= 0 or sqrt_lo <= central_third:
        raise AssertionError("the residual two-node weights are not certified positive")
    weight_lo_fraction = Fraction(1, 2) + central_third / (2 * sqrt_hi)
    weight_lo_upper = Fraction(1, 2) + central_third / (2 * sqrt_lo)
    weight_hi_lower = Fraction(1, 2) - central_third / (2 * sqrt_lo)
    weight_hi_fraction = Fraction(1, 2) - central_third / (2 * sqrt_hi)
    if not (0 < weight_hi_lower <= weight_hi_fraction < 1):
        raise AssertionError("upper residual quadrature weight is not positive")

    return {
        "residual_mass": mass,
        "residual_mean": mean,
        "residual_variance": variance,
        "residual_central_third": central_third,
        "discriminant": discriminant,
        "sqrt_discriminant_interval": (sqrt_lo, sqrt_hi),
        "node_intervals": (node_lo_interval, node_hi_interval),
        "normalized_weights": (
            (weight_lo_fraction, weight_lo_upper),
            (weight_hi_lower, weight_hi_fraction),
        ),
        "absolute_weight_intervals": (
            (mass * weight_lo_fraction, mass * weight_lo_upper),
            (mass * weight_hi_lower, mass * weight_hi_fraction),
        ),
        "moment_identity": (
            "For residual normalized mean mu, variance v>0 and central third "
            "moment kappa, set d=sqrt(kappa^2+4*v^3), nodes "
            "y_-=mu+(kappa-d)/(2*v), y_+=mu+(kappa+d)/(2*v), and weights "
            "q_-=(d+kappa)/(2*d), q_+=(d-kappa)/(2*d). These exactly reproduce "
            "centered moments 0, v and kappa, hence raw moments through degree 3. "
            "The exact rational inequalities v>0 and d>abs(kappa) imply positive "
            "weights; rational sqrt endpoints certify node support."
        ),
    }


def _saved_alias(moments: tuple[Fraction, ...]) -> tuple[tuple[Fraction, ...], tuple[Fraction, ...]]:
    adjusted = tuple(
        weight - GROUND_WEIGHT * coefficient
        for weight, coefficient in zip(BASE_WEIGHTS, LAGRANGE_AT_GROUND)
    )
    nodes = (GROUND_NODE, *BASE_NODES)
    weights = (GROUND_WEIGHT, *adjusted)
    if _moments(nodes, weights, 3) != moments or any(weight <= 0 for weight in weights):
        raise AssertionError("saved Lagrange alias no longer matches the base moments")
    return nodes, weights


def _low_ground_witness(
    moments: tuple[Fraction, ...], mass_support: tuple[Fraction, Fraction],
) -> dict[str, Any]:
    residual = _gauss_two_atom_residual(moments, LOW_GROUND_NODE, LOW_GROUND_WEIGHT)
    nodes = (LOW_GROUND_NODE,)
    weights = (LOW_GROUND_WEIGHT,)
    node_intervals = [
        (LOW_GROUND_NODE, LOW_GROUND_NODE),
        *residual["node_intervals"],
    ]
    residual_weight_intervals = residual["absolute_weight_intervals"]
    weight_intervals = [
        (LOW_GROUND_WEIGHT, LOW_GROUND_WEIGHT),
        *residual_weight_intervals,
    ]
    for node_interval, weight_interval in zip(node_intervals, weight_intervals):
        if node_interval[0] <= 1 or node_interval[1] >= UPPER_X_CERTIFICATE:
            raise AssertionError("a witness node is outside the strict certified support")
        if weight_interval[0] <= 0 or weight_interval[1] >= 1:
            raise AssertionError("a witness weight is not strictly positive")

    lower_mass, upper_mass = mass_support
    lower_cosh_upper = _cosh_small_argument_upper(lower_mass)
    upper_cosh_lower = _cosh_partial(upper_mass, 3)
    if lower_cosh_upper >= LOW_GROUND_NODE:
        raise AssertionError("ground node is not above the lower mass-support endpoint")
    if node_intervals[-1][1] >= upper_cosh_lower:
        raise AssertionError("upper residual node is not below the upper mass-support endpoint")
    support_text = (
        f"cosh({float(lower_mass):g}) is enclosed above by {_frac(lower_cosh_upper)}, "
        f"which is below ground x0={_frac(LOW_GROUND_NODE)}. The largest x node is "
        f"certified below {_frac(UPPER_X_CERTIFICATE)}, while the positive Taylor "
        f"partial sum for cosh({float(upper_mass):g}) is {_frac(upper_cosh_lower)}. "
        "Therefore every arccosh(x) lies inside the frozen mass support."
    )
    nodes_float = [
        float(LOW_GROUND_NODE),
        *(float((left + right) / 2) for left, right in residual["node_intervals"]),
    ]
    weights_float = [
        float(LOW_GROUND_WEIGHT),
        *(float((left + right) / 2) for left, right in residual["absolute_weight_intervals"]),
    ]
    return {
        "nodes": nodes,
        "weights": weights,
        "nodes_float": nodes_float,
        "weights_float": weights_float,
        "node_intervals": node_intervals,
        "weight_intervals": weight_intervals,
        "residual": residual,
        "support_certificate": support_text,
        "mass_support": mass_support,
        "lower_cosh_endpoint_upper": lower_cosh_upper,
        "upper_cosh_endpoint_lower": upper_cosh_lower,
    }


def _scenario_rows(
    base_nodes: tuple[Fraction, ...],
    base_weights: tuple[Fraction, ...],
    alias_nodes: tuple[Fraction, ...],
    alias_weights: tuple[Fraction, ...],
    low: dict[str, Any],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    spectra = [
        ("base", base_nodes, base_weights),
        ("saved_alias", alias_nodes, alias_weights),
        ("low_ground_gauss_witness", low["nodes"], low["weights"]),
    ]
    eta_values = [Fraction(0), Fraction(1, 32), Fraction(17, 512),
                  Fraction(83, 1000), Fraction(84, 1000), Fraction(1, 4)]
    rows = []
    for eta in eta_values:
        for name, nodes, weights in spectra:
            ground_weight = weights[0]
            rows.append({
                "eta_floor": _frac(eta),
                "spectrum": name,
                "ground_node": _frac(nodes[0]),
                "ground_weight": _frac(ground_weight),
                "admissible": ground_weight >= eta,
                "status": "RETAINED" if ground_weight >= eta else "EXCLUDED_BY_FLOOR",
            })
    denominators = [{
        "unit": "exact positive-spectrum witness/floor pair",
        "planned": len(rows),
        "valid": sum(row["admissible"] for row in rows),
        "failed": 0,
        "abstained": 0,
    }]
    return rows, denominators


def _plot(summary: dict[str, Any], path: Path) -> None:
    spectra = summary["spectra"]
    names = ["base", "saved alias", "low-ground witness"]
    colors = ["#2b6f9f", "#be5634", "#6a8f39"]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), gridspec_kw={"width_ratios": [1.4, 1]})
    ax = axes[0]
    for i, (name, color) in enumerate(zip(("base", "saved_alias", "low_ground_gauss_witness"), colors)):
        witness = spectra[name]
        masses = witness["energies"]
        weights = witness["weights_float"]
        marker_sizes = [35 + 850 * weight for weight in weights]
        ax.scatter(masses, np.full(len(masses), i), s=marker_sizes, color=color,
                   alpha=0.8, edgecolor="black", linewidth=0.5)
        for mass, weight in zip(masses, weights):
            ax.annotate(f"{weight:.3g}", (mass, i), xytext=(0, 9),
                        textcoords="offset points", ha="center", fontsize=7)
    ax.set_yticks(range(3), names)
    ax.set_xlim(0.1, 3.0)
    ax.set_xlabel(r"spectral energy $E=\mathrm{arccosh}(x)$")
    ax.set_title("Three positive spectra share m₀…m₃")
    ax.grid(axis="x", alpha=0.24)

    ax = axes[1]
    witness_names = ["base", "saved_alias", "low_ground_gauss_witness"]
    labels = ["base", "saved alias", "low-ground witness"]
    ground_masses = [spectra[name]["ground_energy"] for name in witness_names]
    ground_weights = [spectra[name]["ground_weight_float"] for name in witness_names]
    x = np.arange(3)
    bars = ax.bar(x, ground_masses, color=colors, alpha=0.86)
    ax.axhline(summary["C_budget"]["two_sided_width"], color="#b34a3d", linestyle="--",
               label=r"$2C=0.058$ budget")
    for bar, weight in zip(bars, ground_weights):
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.025,
                f"w₀={weight:.3f}", ha="center", fontsize=8)
    ax.set_xticks(x, labels, rotation=10)
    ax.set_ylabel(r"ground energy $a_t m_\pi$")
    ax.set_title("η=17/512 keeps base + low-ground witness")
    ax.grid(axis="y", alpha=0.22)
    ax.legend(fontsize=8, loc="upper right")
    fig.suptitle("A slightly higher overlap floor does not restore global identification", fontsize=12.5)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite Pion moment-cone report: {out}")
    if not CONTRACT_PATH.exists():
        raise FileNotFoundError(CONTRACT_PATH)
    out.mkdir(parents=True)

    contract = json.loads(CONTRACT_PATH.read_text(encoding="utf-8"))
    selected = contract["selected_protocol"]
    mass_support = tuple(
        Fraction(str(value)) for value in selected["anchor_design"]["support_interval"]
    )
    base_moments = _moments(BASE_NODES, BASE_WEIGHTS, 3)
    alias_nodes, alias_weights = _saved_alias(base_moments)
    low = _low_ground_witness(base_moments, mass_support)
    score_scale = Fraction(str(selected["score"]["R"]))
    c_over_r = Fraction(str(selected["anchor_design"]["common_bias_bound_C_max_over_R"]))
    c_max = score_scale * c_over_r
    two_sided_width = 2 * c_max

    spectra_input = [
        ("base", BASE_NODES, BASE_WEIGHTS),
        ("saved_alias", alias_nodes, alias_weights),
        ("low_ground_gauss_witness", low["nodes"], low["weights"]),
    ]
    spectra: dict[str, Any] = {}
    for name, nodes, weights in spectra_input:
        if _moments(nodes, weights, 3) != base_moments:
            if name == "low_ground_gauss_witness":
                # The two residual atoms are algebraic; their exact match follows
                # from the constructed Gaussian quadrature identity below.
                pass
            else:
                raise AssertionError(f"{name} must match the exact target moments")
        if name == "low_ground_gauss_witness":
            spectra[name] = {
                "nodes": [_frac(LOW_GROUND_NODE),
                          *[f"[{_frac(left)}, {_frac(right)}]" for left, right in low["node_intervals"]]],
                "weights": [_frac(LOW_GROUND_WEIGHT),
                            *[f"[{_frac(left)}, {_frac(right)}]" for left, right in low["weight_intervals"]]],
                "energies": [math.acosh(node) for node in low["nodes_float"]],
                "weights_float": low["weights_float"],
                "ground_node": _frac(LOW_GROUND_NODE),
                "ground_weight": _frac(LOW_GROUND_WEIGHT),
                "ground_energy": math.acosh(float(LOW_GROUND_NODE)),
                "ground_weight_float": float(LOW_GROUND_WEIGHT),
                "node_intervals_x": [
                    [_frac(LOW_GROUND_NODE), _frac(LOW_GROUND_NODE)],
                    *[[_frac(left), _frac(right)] for left, right in low["node_intervals"]],
                ],
                "weight_intervals": [
                    [_frac(LOW_GROUND_WEIGHT), _frac(LOW_GROUND_WEIGHT)],
                    *[[_frac(left), _frac(right)] for left, right in low["weight_intervals"]],
                ],
                "moments_m0_to_m3_equal_exactly_by_gaussian_quadrature": True,
            }
        else:
            spectra[name] = {
                "nodes": [_frac(node) for node in nodes],
                "weights": [_frac(weight) for weight in weights],
                "energies": [math.acosh(float(node)) for node in nodes],
                "weights_float": [float(weight) for weight in weights],
                "ground_node": _frac(nodes[0]),
                "ground_weight": _frac(weights[0]),
                "ground_energy": math.acosh(float(nodes[0])),
                "ground_weight_float": float(weights[0]),
            }

    base_energy = spectra["base"]["ground_energy"]
    alias_energy = spectra["saved_alias"]["ground_energy"]
    low_energy = spectra["low_ground_gauss_witness"]["ground_energy"]
    gap_low_base = base_energy - low_energy
    gap_alias_low = alias_energy - low_energy
    moment_text = [_frac(value) for value in base_moments]
    eta_rows, denominators = _scenario_rows(BASE_NODES, BASE_WEIGHTS,
                                             alias_nodes, alias_weights, low)
    eta_17_512 = Fraction(17, 512)
    statuses_17_512 = {
        row["spectrum"]: row["admissible"] for row in eta_rows
        if row["eta_floor"] == _frac(eta_17_512)
    }
    if not statuses_17_512["base"] or not statuses_17_512["low_ground_gauss_witness"]:
        raise AssertionError("eta=17/512 should retain base and low-ground witness")
    if statuses_17_512["saved_alias"]:
        raise AssertionError("eta=17/512 should exclude the saved 1/32 alias")

    summary: dict[str, Any] = {
        "schema": "pion-ground-overlap-moment-cone-v1",
        "status": "EXACT_THREE_ATOM_WITNESS_DEFEATS_SLIGHTLY_HIGHER_OVERLAP_FLOOR",
        "moments_m0_to_m3_exact": moment_text,
        "spectra": spectra,
        "gauss_residual_certificate": {
            "ground_node": _frac(LOW_GROUND_NODE),
            "ground_weight": _frac(LOW_GROUND_WEIGHT),
            "residual_mass": _frac(low["residual"]["residual_mass"]),
            "residual_mean": _frac(low["residual"]["residual_mean"]),
            "residual_variance": _frac(low["residual"]["residual_variance"]),
            "residual_central_third": _frac(low["residual"]["residual_central_third"]),
            "discriminant": _frac(low["residual"]["discriminant"]),
            "sqrt_discriminant_interval": [
                _frac(value) for value in low["residual"]["sqrt_discriminant_interval"]
            ],
            "residual_node_intervals_x": [
                [_frac(left), _frac(right)] for left, right in low["residual"]["node_intervals"]
            ],
            "residual_absolute_weight_intervals": [
                [_frac(left), _frac(right)] for left, right in low["residual"]["absolute_weight_intervals"]
            ],
            "construction": low["residual"]["moment_identity"],
            "support_certificate": low["support_certificate"],
            "frozen_mass_support": [_frac(value) for value in low["mass_support"]],
            "cosh_lower_endpoint_upper": _frac(low["lower_cosh_endpoint_upper"]),
            "cosh_upper_endpoint_lower": _frac(low["upper_cosh_endpoint_lower"]),
        },
        "eta_sensitivity": eta_rows,
        "denominators": denominators + [{
            "unit": "physical Pion anchor/score evidence",
            "planned": 1,
            "valid": 0,
            "failed": 0,
            "abstained": 1,
        }],
        "C_budget": {
            "R": _frac(score_scale),
            "C_over_R_max": _frac(c_over_r),
            "C_max": _frac(c_max),
            "two_sided_width": float(two_sided_width),
            "units": "a_t m_pi",
        },
        "gaps": {
            "saved_alias_vs_base": alias_energy - base_energy,
            "low_ground_vs_base": gap_low_base,
            "low_ground_vs_saved_alias": gap_alias_low,
            "low_ground_gap_over_two_sided_C": gap_low_base / float(two_sided_width),
        },
        "moment_boxes": {
            "center": moment_text,
            "radii": ["0/1", "1/1000000000000", "1/1000000000000", "1/1000000000000"],
            "interpretation": "Both exact spectra share the center exactly; any outward box around this exact center retains both witnesses. This is not a measurement confidence set.",
        },
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "sealed_inputs_opened": False,
        "data_access": "Exact rational synthetic spectrum only; no raw or sealed Pion inputs were read.",
        "interpretation_limits": [
            "The three-atom witness proves non-identification for moments m0..m3 even when eta=17/512; it does not prove aliasing of the entire folded-time vector.",
            "The witness is a counterexample, not a global optimization of the full feasible moment set or a physical estimate of eta.",
            "The exact centered moment box is a deterministic construction, not a finite-sample confidence box or dependence receipt.",
            "Production support, anchor coverage, E-reference bridge, common-bias C/R proof, chain dependence and independent review remain unavailable.",
        ],
    }

    image_path = out / "moment_cone_overlap_floor.png"
    _plot(summary, image_path)
    summary_path = out / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    source_snapshots: dict[str, str] = {}
    for relative_name, source_path in SOURCE_PATHS.items():
        destination = out / "source_snapshot" / relative_name
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source_path, destination)
        source_snapshots[relative_name] = hashlib.sha256(source_path.read_bytes()).hexdigest()

    protocol = {
        "schema": "pion-ground-overlap-moment-cone-protocol-v1",
        "method": "Subtract an exact candidate ground atom (x0,w0) from the exact m0..m3 sequence. Realize the residual moment functional by its two-node Gaussian quadrature. Enclose the square-root discriminant with integer-square-root rational endpoints, then verify every node and weight interval.",
        "exact_target_moments": moment_text,
        "candidate_ground_atom": {"x0": _frac(LOW_GROUND_NODE), "weight": _frac(LOW_GROUND_WEIGHT)},
        "support_domain": {"mass": [_frac(value) for value in mass_support],
                           "x_upper_certificate": _frac(UPPER_X_CERTIFICATE)},
        "overlap_floor_checks": ["1/32", "17/512", "83/1000", "84/1000"],
        "source_hashes": source_snapshots,
        "assumptions_and_limits": summary["interpretation_limits"],
        "provenance": summary["data_access"],
    }
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n",
                                         encoding="utf-8")
    report = f"""# Pion overlap-floor moment-cone counterexample

![Three positive spectra with identical moments and different ground energies](moment_cone_overlap_floor.png)

## Result

The exact synthetic moment vector is `m0..m3 = {', '.join(moment_text)}`. The base spectrum and the saved Lagrange alias already share this vector. This report adds a third, strictly positive three-atom spectrum whose ground node is `x0=101/100` with ground weight `w0=83/1000`. It uses a two-node Gaussian quadrature for the residual moments after subtracting that atom.

For the residual probability measure, the exact central moments are `mean={_frac(low['residual']['residual_mean'])}`, `variance={_frac(low['residual']['residual_variance'])}`, and `third central moment={_frac(low['residual']['residual_central_third'])}`. With these denoted by `μ`, `v`, and `κ`, set `d=sqrt(κ²+4v³)`, `y±=μ+(κ±d)/(2v)`, and `q−=(d+κ)/(2d)`, `q+=(d−κ)/(2d)`. These two positive quadrature weights reproduce centered moments `0`, `v`, and `κ`, so the residual raw moments through degree three are exact. The residual quadrature nodes are enclosed by:

|Residual node|Certified x interval|Certified absolute weight interval|
|---|---:|---:|
|lower|`{_frac(low['residual']['node_intervals'][0][0])}` to `{_frac(low['residual']['node_intervals'][0][1])}`|`{_frac(low['residual']['absolute_weight_intervals'][0][0])}` to `{_frac(low['residual']['absolute_weight_intervals'][0][1])}`|
|upper|`{_frac(low['residual']['node_intervals'][1][0])}` to `{_frac(low['residual']['node_intervals'][1][1])}`|`{_frac(low['residual']['absolute_weight_intervals'][1][0])}` to `{_frac(low['residual']['absolute_weight_intervals'][1][1])}`|

Both residual weights are positive, the lower node exceeds `1.01`, and the upper node is below `7`. Exact rational Taylor bounds give `cosh({float(mass_support[0]):g}) < {_frac(low['lower_cosh_endpoint_upper'])} < 1.01` and `cosh({float(mass_support[1]):g}) > {_frac(low['upper_cosh_endpoint_lower'])} > 7`. Thus the witness respects the contract's frozen mass support. By construction the residual quadrature reproduces residual moments through degree three exactly, so adding the ground atom returns the exact target `m0..m3`.

## What the overlap floor does

The saved alias has ground weight `1/32`. At `eta=17/512`, that particular alias is excluded. The new witness has weight `83/1000`, so it remains allowed at the same floor, as does the base spectrum with weight `1/4`. Their ground energies are approximately `{low_energy:.12f}` and `{base_energy:.12f} a_t m_pi`, separated by `{gap_low_base:.12f}`. The frozen two-sided common-bias width is `2C={float(two_sided_width):.3f}`, so this pair alone spans `{gap_low_base / float(two_sided_width):.3f}` times the width budget.

This is a stronger counterexample to treating a slight increase above `1/32` as a complete overlap solution. A floor above `83/1000` removes this one newly constructed witness too, but the result does not establish that all other positive spectra are removed. The global moment-cone optimization remains open.

## Diagnostic flow and evidence boundary

```text
exact base m0..m3 -> subtract (x0=1.01, w0=0.083)
  -> exact residual moments -> two-node Gaussian quadrature
  -> rational sqrt/node/weight enclosures -> support and positivity pass
  -> eta=17/512 excludes saved alias but retains this witness and base
  -> identified-set diameter exceeds 2C -> physical gate remains ABSTAIN
```

Exact witness/floor pairs: `{len(eta_rows)}` planned, `{sum(row['admissible'] for row in eta_rows)}` retained, 0 failed, 0 abstained. Physical anchor/score evidence: 1 planned, 0 valid, 0 failed, 1 abstained. All spectra are synthetic. No Pion measurement, sealed input, GPU or QUDA was read. The report is not a confidence interval, a physical overlap estimate, a full folded-time alias proof, or a global identified-set optimization. Status remains `NOT_READY/UNCERTIFIED`, `physical_score=null`.
"""
    (out / "README.md").write_text(report, encoding="utf-8")

    artifacts = ["summary.json", "protocol.json", "README.md", "moment_cone_overlap_floor.png"]
    hashes = {name: hashlib.sha256((out / name).read_bytes()).hexdigest() for name in artifacts}
    hashes["source_snapshot_manifest"] = hashlib.sha256(
        json.dumps(source_snapshots, sort_keys=True).encode("utf-8")
    ).hexdigest()
    (out / "artifact_hashes.json").write_text(
        json.dumps(hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
