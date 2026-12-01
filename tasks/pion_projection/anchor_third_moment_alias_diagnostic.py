"""Test whether an additional folded-PP feature separates a known alias pair."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .anchor_multitime_alias_diagnostic import _models
from .anchor_scalar_reader import fold_pp_even


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "anchor_third_moment_alias_20261201_v1"
SOURCE_PATHS = (
    "tasks/pion_projection/anchor_third_moment_alias_diagnostic.py",
    "tasks/pion_projection/anchor_multitime_alias_diagnostic.py",
    "tasks/pion_projection/anchor_scalar_reader.py",
    "tests/test_pion_anchor_third_moment_alias.py",
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _moment_rows() -> list[dict[str, Any]]:
    rows = []
    for model in _models():
        masses = np.asarray(model["masses"], dtype=np.float64)
        weights = np.asarray(model["weights_at_t4"], dtype=np.float64)
        if np.any(weights <= 0.0) or not np.isclose(weights.sum(), 1.0, rtol=0.0, atol=1e-12):
            raise ArithmeticError("alias fixture must retain positive normalized t=4 weights")
        x = np.cosh(masses)
        m1, m2, m3 = [float(np.dot(weights, x**power)) for power in (1, 2, 3)]
        correlator = np.asarray(model["correlator"], dtype=np.float64)
        folded = np.asarray(fold_pp_even(correlator), dtype=np.float64)
        h3 = float((folded[1] + folded[7]) / (2.0 * folded[4]))
        m3_from_h3 = float((h3 + 3.0*m1) / 4.0)
        m0_matrix = np.asarray([[1.0, m1], [m1, m2]], dtype=np.float64)
        m1_matrix = np.asarray([[m1, m2], [m2, m3]], dtype=np.float64)
        chol = np.linalg.cholesky(m0_matrix)
        inverse = np.linalg.solve(chol, np.eye(2))
        pencil = inverse @ m1_matrix @ inverse.T
        lambda_min = float(np.linalg.eigvalsh((pencil + pencil.T) * 0.5)[0])
        rows.append({
            "model_id": model["model_id"],
            "ground_mass": float(model["ground_mass"]),
            "ground_cosh": float(np.cosh(model["ground_mass"])),
            "t4_weights": weights.tolist(),
            "moments_m1_m2_m3": [m1, m2, m3],
            "h3_from_C1_C7": h3,
            "m3_from_h3_identity": m3_from_h3,
            "m3_identity_abs_error": abs(m3 - m3_from_h3),
            "lambda_min_float64_diagnostic": lambda_min,
            "mass_from_lambda_min_float64_diagnostic": float(np.arccosh(lambda_min)),
        })
    return rows


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite third-moment alias report: {out}")
    out.mkdir(parents=True)
    rows = _moment_rows()
    if len(rows) != 2:
        raise ArithmeticError("expected the frozen two-spectrum alias pair")
    m3_gap = abs(rows[1]["moments_m1_m2_m3"][2] - rows[0]["moments_m1_m2_m3"][2])
    h3_gap = abs(rows[1]["h3_from_C1_C7"] - rows[0]["h3_from_C1_C7"])
    critical_halfwidth = 0.5 * m3_gap
    halfwidths = np.linspace(0.0, 0.0045, 181)
    remaining_separation = np.maximum(0.0, m3_gap - 2.0*halfwidths)

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.5), constrained_layout=True)
    axes[0].plot(halfwidths, remaining_separation, color="#24588a", linewidth=2)
    axes[0].axvline(critical_halfwidth, color="#bd4e2c", linestyle="--",
                    label=f"overlap threshold = {critical_halfwidth:.6f}")
    axes[0].fill_between(halfwidths, remaining_separation, 0.0,
                         where=remaining_separation > 0.0, color="#5a9a79", alpha=0.22,
                         label="m3 boxes remain disjoint")
    axes[0].set(xlabel=r"assumed half-width $\epsilon$ on each normalized $m_3$",
                ylabel="gap between the two m3 intervals",
                title="The added moment separates this alias only below a noise threshold")
    axes[0].grid(alpha=0.24)
    axes[0].legend(frameon=False, fontsize=8)

    centers = [row["moments_m1_m2_m3"][2] for row in rows]
    masses = [row["ground_mass"] for row in rows]
    upper = [row["mass_from_lambda_min_float64_diagnostic"] for row in rows]
    xloc = np.arange(2)
    axes[1].errorbar(xloc, centers, yerr=[np.full(2, 1.0e-3), np.full(2, 1.0e-3)],
                     fmt="o", capsize=4, color="#24588a", label=r"$m_3\pm 0.001$ (toy box)")
    axes[1].set_xticks(xloc, [row["model_id"].replace("ground_mass_", "m=") for row in rows])
    axes[1].set_ylabel(r"$m_3=E_{t=4}[\cosh^3(E)]$")
    axes[1].set_title("Same four original ratios, different third moment")
    axes[1].grid(axis="y", alpha=0.24)
    mass_axis = axes[1].twinx()
    mass_axis.scatter(xloc, masses, marker="D", color="#bd4e2c", s=38,
                      label="known toy ground mass")
    mass_axis.scatter(xloc, upper, marker="v", color="#777777", s=48,
                      label=r"float64 $\lambda_{min}$ diagnostic")
    mass_axis.set_ylabel(r"mass $a_t m_\pi$")
    handles1, labels1 = axes[1].get_legend_handles_labels()
    handles2, labels2 = mass_axis.get_legend_handles_labels()
    axes[1].legend(handles1 + handles2, labels1 + labels2,
                   frameon=False, fontsize=8, loc="center right")
    fig.suptitle("Pion anchor: a higher positive-spectral moment is a candidate feature, not a certificate")
    fig.savefig(out / "third_moment_alias_sensitivity.png", dpi=180)
    plt.close(fig)

    summary = {
        "schema": "pion-anchor-third-moment-alias-diagnostic-v1",
        "status": "SYNTHETIC_ALIAS_SENSITIVITY_ONLY",
        "method": {
            "periodic_extent": 16,
            "spectral_variable": "X=cosh(E) under positive normalized t=4 folded-PP weights",
            "m1": "(C_fold(3)+C_fold(5))/(2*C_fold(4)) = E[X]",
            "m2": "(C_fold(2)+2*C_fold(4)+C_fold(6))/(4*C_fold(4)) = E[X^2]",
            "h3": "(C_fold(1)+C_fold(7))/(2*C_fold(4)) = E[cosh(3E)]",
            "m3": "(h3+3*m1)/4 = E[X^3]",
            "ground_cosh_bound": "for fixed z, E[(X-x0)(a+bX)^2]>=0, so x0<=z^T M1 z/(z^T M0 z); the minimum generalized eigenvalue is a tight-pencil limit, not automatically a confidence bound",
            "moment_matrices": "M0=[[1,m1],[m1,m2]], M1=[[m1,m2],[m2,m3]]",
            "numerical_method": "binary64 NumPy Cholesky/solve/eigvalsh and arccosh; diagnostic values only, no outward error enclosure or interval certification",
        },
        "known_alias_pair": rows,
        "comparison": {
            "m1_abs_difference": abs(rows[1]["moments_m1_m2_m3"][0] - rows[0]["moments_m1_m2_m3"][0]),
            "m2_abs_difference": abs(rows[1]["moments_m1_m2_m3"][1] - rows[0]["moments_m1_m2_m3"][1]),
            "m3_abs_difference": m3_gap,
            "h3_abs_difference": h3_gap,
            "largest_symmetric_m3_halfwidth_with_disjoint_boxes": critical_halfwidth,
            "interpretation": "The two stored deterministic m3 boxes are disjoint only when each half-width is strictly below half the center separation; this is not a confidence or coverage statement.",
        },
        "denominators": {
            "synthetic_spectra": {"planned": 2, "valid": 2, "failed": 0, "abstained": 0},
            "physical_anchor_inputs": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
        "limitations": [
            "The current four-feature alias was constructed to match C2,C3,C5,C6; adding C1/C7 can separate this one pair but does not prove injectivity over the admissible positive-spectral class.",
            "The generalized-eigenvalue mass value is loose for these multi-state examples, has no outward error enclosure and is not a numerically certified upper bound; it also supplies no positive ground-mass lower endpoint.",
            "C1 and C7 have no calibrated noise/thermal/systematic budget here; normalized m3 is a high-order moment sensitive to excited-state tails.",
            "No anchor-chain dependence, ground-weight floor, target bridge, common-bias C/R receipt, production reader, or sealed split was evaluated.",
        ],
        "physical_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "data_access": "Only the saved deterministic synthetic alias generator and its source were used; no raw Pion data, sealed input, GPU, or QUDA was read.",
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n",
                                       encoding="utf-8")
    protocol = {
        "schema": "pion-anchor-third-moment-alias-protocol-v1",
        "source_hashes": {path: _sha(ROOT / path) for path in SOURCE_PATHS},
        "input_source": "the frozen synthetic two-spectrum alias generator; its output is a method fixture, not a measurement",
        "numerical_note": "binary64 synthetic moment calculation; generalized-eigenvalue and mass values are ordinary diagnostics without outward error enclosure; differences are many orders above ordinary rounding here, but no interval confidence or coverage claim is made",
        "independent_review": "not performed",
    }
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n",
                                         encoding="utf-8")
    readme = f"""# Pion anchor higher-moment alias screen

This synthetic diagnostic takes the existing positive periodic PP alias pair that matches normalized `C2,C3,C5,C6` and asks whether an additional `C1,C7` feature would distinguish it. With `X=cosh(E)` and positive weights normalized at `t=4`,

```text
m1=(C3+C5)/(2*C4)=E[X]
m2=(C2+2*C4+C6)/(4*C4)=E[X^2]
h3=(C1+C7)/(2*C4)=E[cosh(3E)]
m3=(h3+3*m1)/4=E[X^3].
```

For ground node `x0=cosh(m_ground)` and any fixed `z=(a,b)`, positivity gives
`E[(X-x0)(a+bX)^2] >= 0`, hence `x0 <= z^T M1 z/(z^T M0 z)` with `M0=[[1,m1],[m1,m2]]` and `M1=[[m1,m2],[m2,m3]]`. This is an upper ceiling on ground mass; the existing second-moment overlap route would still be needed for a lower endpoint.

![Added third-moment sensitivity for the known alias pair](third_moment_alias_sensitivity.png)

For the saved alias pair, `m1` and `m2` match to floating precision, while `m3` differs by `{m3_gap:.8g}` and `h3` differs by `{h3_gap:.8g}`. Symmetric `m3` boxes remain disjoint only while each deterministic half-width is below `{critical_halfwidth:.8g}`. The ordinary binary64 generalized-eigenvalue diagnostic maps to mass values `{rows[0]['mass_from_lambda_min_float64_diagnostic']:.4f}` and `{rows[1]['mass_from_lambda_min_float64_diagnostic']:.4f}`, far above the actual ground masses `{rows[0]['ground_mass']:.2f}` and `{rows[1]['ground_mass']:.2f}`. These values have no outward error enclosure and must not be read as certified ceilings. Thus the added moment can distinguish this constructed pair under a sufficiently narrow box, but this screen does not solve general ground-mass identification.

Text flow: `same positive PP spectrum -> candidate-independent C1..C7 mean box -> compute m1,m2,m3 -> test higher-moment alias separation and conditional mass ceiling -> propagate an identified set only if joint coverage and target bridge are separately certified`. `C1/C7` tail noise, thermal corrections and high-order moment coverage need their own budget. No production schema or score path is changed.

Synthetic spectra denominator is `2/2/0/0`; physical anchor denominator is `1/0/0/1`. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {path.name: _sha(path) for path in sorted(out.iterdir()) if path.is_file()}
    (out / "artifact_hashes.json").write_text(json.dumps(artifacts, indent=2, sort_keys=True) + "\n",
                                               encoding="utf-8")
    return summary


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(build(args.output), indent=2, sort_keys=True))
