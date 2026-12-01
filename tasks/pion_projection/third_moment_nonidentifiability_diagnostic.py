"""Exact positive-spectrum witness: moments through degree three miss x0."""
from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parents[2]
TASK_DIR = Path(__file__).resolve().parent
DEFAULT_OUT = TASK_DIR / "pion_three_moment_alias_20261201_v1"
BASE_NODES = tuple(Fraction(n, d) for n, d in ((3, 2), (7, 4), (2, 1), (9, 4)))
BASE_WEIGHTS = (Fraction(1, 4),) * 4
GROUND_NODE = Fraction(5, 4)
GROUND_WEIGHT = Fraction(1, 32)
LAGRANGE_AT_GROUND = (4, -6, 4, -1)


def _moments(nodes: tuple[Fraction, ...], weights: tuple[Fraction, ...], degree: int = 3):
    return tuple(sum(weight * node**power for node, weight in zip(nodes, weights))
                 for power in range(degree + 1))


def _format(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def build(output: str | Path = DEFAULT_OUT) -> dict[str, object]:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite Pion moment alias report: {out}")
    out.mkdir(parents=True)

    adjusted_base_weights = tuple(
        weight - GROUND_WEIGHT * coefficient
        for weight, coefficient in zip(BASE_WEIGHTS, LAGRANGE_AT_GROUND)
    )
    alternative_nodes = (GROUND_NODE, *BASE_NODES)
    alternative_weights = (GROUND_WEIGHT, *adjusted_base_weights)
    base_moments = _moments(BASE_NODES, BASE_WEIGHTS)
    alternative_moments = _moments(alternative_nodes, alternative_weights)
    if any(weight <= 0 for weight in alternative_weights):
        raise AssertionError("the alternative spectrum must have strictly positive weights")
    if base_moments != alternative_moments:
        raise AssertionError("the Lagrange witness must preserve moments through degree three")

    base_energy = math.acosh(float(min(BASE_NODES)))
    alternative_energy = math.acosh(float(GROUND_NODE))
    ground_energy_gap = base_energy - alternative_energy
    moment_rows = [
        {"power": power, "base": _format(base_moments[power]),
         "alternative": _format(alternative_moments[power]), "difference": "0/1"}
        for power in range(4)
    ]
    weights = {
        "base": [{"x": _format(node), "weight": _format(weight)}
                 for node, weight in zip(BASE_NODES, BASE_WEIGHTS)],
        "alternative": [{"x": _format(node), "weight": _format(weight)}
                        for node, weight in zip(alternative_nodes, alternative_weights)],
    }

    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.3), constrained_layout=True)
    powers = np.arange(4)
    moment_values = np.asarray([float(value) for value in base_moments])
    axes[0].plot(powers, moment_values, "o-", color="#286b9b", label="base spectrum")
    axes[0].plot(powers, [float(value) for value in alternative_moments], "x",
                 markersize=9, color="#bf512d", label="alternative spectrum")
    axes[0].set_xticks(powers, [r"$m_0$", r"$m_1$", r"$m_2$", r"$m_3$"])
    axes[0].set_ylabel("exact moment value")
    axes[0].set_title("All four moments coincide exactly")
    axes[0].grid(alpha=0.25)
    axes[0].legend(frameon=False)

    axes[1].bar([0, 1], [base_energy, alternative_energy],
                color=["#286b9b", "#bf512d"], width=0.58)
    axes[1].set_xticks([0, 1], [r"base: $x_0=3/2$", r"alternative: $x_0=5/4$"])
    axes[1].set_ylabel(r"ground energy $E_0=\mathrm{arccosh}(x_0)$")
    axes[1].set_title(f"Different ground energies (gap {ground_energy_gap:.6f})")
    axes[1].grid(axis="y", alpha=0.25)
    fig.suptitle("A positive five-atom spectrum can alias through m₃")
    fig.savefig(out / "three_moment_ground_alias.png", dpi=180)
    plt.close(fig)

    summary = {
        "schema": "pion-positive-spectrum-three-moment-alias-v1",
        "status": "EXACT_NONIDENTIFIABILITY_WITNESS_FOR_MOMENTS_0_TO_3",
        "base_nodes": [_format(value) for value in BASE_NODES],
        "base_weights": [_format(value) for value in BASE_WEIGHTS],
        "alternative_nodes": [_format(value) for value in alternative_nodes],
        "alternative_weights": [_format(value) for value in alternative_weights],
        "moments_m0_to_m3": moment_rows,
        "base_ground_node": _format(min(BASE_NODES)),
        "alternative_ground_node": _format(GROUND_NODE),
        "base_ground_energy_arccosh": base_energy,
        "alternative_ground_energy_arccosh": alternative_energy,
        "ground_energy_gap": ground_energy_gap,
        "weight_sum_base": _format(sum(BASE_WEIGHTS)),
        "weight_sum_alternative": _format(sum(alternative_weights)),
        "denominators": {
            "synthetic_spectra": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
            "physical_anchor_inputs": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
        "physical_score": None,
        "data_access": "Exact rational synthetic spectrum only; no Pion data or sealed inputs were read.",
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n",
                                       encoding="utf-8")
    protocol = {
        "schema": "pion-positive-spectrum-three-moment-alias-protocol-v1",
        "moment_identity": "For degree <=3, the Lagrange interpolation weights at 5/4 on nodes 3/2,7/4,2,9/4 are (4,-6,4,-1). Adding weight e=1/32 at 5/4 and subtracting e times these coefficients preserves m0..m3 exactly.",
        "source_hashes": {
            "diagnostic": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "test": hashlib.sha256((ROOT / "tests/test_pion_three_moment_nonidentifiability.py").read_bytes()).hexdigest(),
        },
        "assumptions_and_limits": [
            "positive discrete spectral weights on x=cosh(E) nodes",
            "this is a witness for moments through degree three, not a proof that the full folded-time vector aliases",
            "no statistical intervals, thermal correction, overlap receipt, anchor/reference bridge or physical source is supplied",
        ],
        "data_access": "No measurement files, sealed inputs, GPU or QUDA were read.",
    }
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n",
                                         encoding="utf-8")
    artifact_hashes = {
        name: hashlib.sha256((out / name).read_bytes()).hexdigest()
        for name in ("summary.json", "protocol.json", "three_moment_ground_alias.png")
    }
    (out / "artifact_hashes.json").write_text(
        json.dumps(artifact_hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = f"""# Exact positive-spectrum alias through the third moment

![Two different ground nodes with identical moments through degree three](three_moment_ground_alias.png)

The base spectrum has nodes `{', '.join(_format(x) for x in BASE_NODES)}` with weights `1/4` each. The alternative adds a lower node `5/4` with weight `1/32` and changes the old weights to `{', '.join(_format(x) for x in adjusted_base_weights)}`. Every weight remains strictly positive and both weight sums equal one.

For nodes `3/2, 7/4, 2, 9/4`, the Lagrange evaluation coefficients at `5/4` are `(4,-6,4,-1)`. Thus, for every polynomial `q` of degree at most three, `q(5/4)=4q(3/2)-6q(7/4)+4q(2)-q(9/4)`. Adding mass `e=1/32` at `5/4` and subtracting `e` times those coefficients from the old weights preserves `m0,m1,m2,m3` exactly.

|Moment|Base|Alternative|
|---|---:|---:|
""" + "\n".join(
        f"|`m{row['power']}`|`{row['base']}`|`{row['alternative']}`|"
        for row in moment_rows
    ) + f"""

Despite this exact equality, the smallest support node changes from `3/2` to `5/4`, so the ground energies differ by `{ground_energy_gap:.12f}`. This shows that adding only the symmetric third moment does not identify the ground node over arbitrary positive spectra. It does **not** prove an alias of every original folded-time feature; the full feature vector and its error boxes need a separate feasibility analysis.

Synthetic spectra P/V/F/A=`2/2/0/0`; physical anchor inputs=`1/0/0/1`. No raw Pion data were read. The report is a deterministic identifiability counterexample, not a statistical coverage or production result. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.

Next CPU method step: add an explicit lower bound on ground-state weight to the residual moment feasible set and compute which overlap floor excludes this witness. Compare the resulting identified mass set with the frozen `C/R` budget and the `N=4000` midpoint release threshold. Do not treat a toy overlap floor as a production receipt; real anchor coverage, positive-spectrum/tail assumptions and the independent E-reference bridge are still required.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    artifact_hashes["README.md"] = hashlib.sha256((out / "README.md").read_bytes()).hexdigest()
    (out / "artifact_hashes.json").write_text(
        json.dumps(artifact_hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
