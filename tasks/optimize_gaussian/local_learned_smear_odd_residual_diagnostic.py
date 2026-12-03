"""Synthetic exact ledger composition for odd-root Clenshaw residuals."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .local_learned_smear_odd_residual import compose_odd_clenshaw_residual_bound

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_odd_residual_20261203_v1"
SOURCE_FILES = (
    "tasks/optimize_gaussian/local_learned_smear_odd_residual.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_residual_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw_residual.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_factorization.py",
    "tests/test_optimize_local_learned_smear_odd_residual.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _json_rationals(value):
    if isinstance(value, Fraction):
        return f"{value.numerator}/{value.denominator}"
    if isinstance(value, dict):
        return {key: _json_rationals(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_rationals(item) for item in value]
    return value


def _fixture() -> dict:
    degree = 5
    stages = []
    for k in range(degree, 0, -1):
        scale = Fraction(1, 10_000 * k)
        stages.append({
            "k": k,
            "residuals": {
                "y_first_action": scale,
                "y_second_action": scale / 2,
                "u_arithmetic": scale / 4,
                "z_arithmetic": scale / 8,
                "clenshaw_double": scale / 16,
                "clenshaw_subtract": scale / 32,
                "coefficient_product": scale / 64,
                "clenshaw_add": scale / 128,
            },
        })
    output_row = {
        "y_first_action": Fraction(1, 1_000_000),
        "y_second_action": Fraction(1, 2_000_000),
        "u_arithmetic": Fraction(1, 4_000_000),
        "z_arithmetic": Fraction(1, 8_000_000),
        "output_subtract": Fraction(1, 16_000_000),
        "coefficient_product": Fraction(1, 32_000_000),
        "output_add": Fraction(1, 64_000_000),
    }
    proof_bytes = b"synthetic exact diagonal Y spectrum in [1/4,1/2]"
    hashes = {
        "operator_hash": hashlib.sha256(b"synthetic Y diagonal operator").hexdigest(),
        "coefficient_hash": hashlib.sha256(b"synthetic exact degree-five coefficients").hexdigest(),
        "input_vector_hash": hashlib.sha256(b"synthetic exact vector fixture").hexdigest(),
        "spectrum_receipt_sha256": hashlib.sha256(proof_bytes).hexdigest(),
    }
    result = compose_odd_clenshaw_residual_bound(
        degree=degree,
        stage_rows=stages,
        output_row=output_row,
        coefficient_l1_upper_bound=Fraction(3, 2),
        input_vector_error_norm_upper_bound=Fraction(1, 10**6),
        spectrum_interval=(Fraction(1, 4), Fraction(1, 2)),
        **hashes,
    )
    return {
        "degree": degree,
        "stage_inputs": stages,
        "output_inputs": output_row,
        "operator_fixture": "Y=diag(1/4,1/2), exact Hermitian contraction",
        "proof_fixture": proof_bytes.decode("ascii"),
        "hashes": hashes,
        "result": result,
    }


def _negative_controls(fixture: dict) -> list[dict]:
    controls = []
    try:
        compose_odd_clenshaw_residual_bound(
            degree=fixture["degree"],
            stage_rows=fixture["stage_inputs"][:-1],
            output_row=fixture["output_inputs"],
            coefficient_l1_upper_bound=Fraction(3, 2),
            input_vector_error_norm_upper_bound=Fraction(1, 10**6),
            spectrum_interval=(Fraction(1, 4), Fraction(1, 2)),
            **fixture["hashes"],
        )
        raise AssertionError("incomplete stage ledger was unexpectedly accepted")
    except ValueError as exc:
        controls.append({
            "name": "missing_recurrence_stage",
            "status": "ABSTAIN_INCOMPLETE_STAGE_LEDGER",
            "reason": str(exc),
        })
    try:
        compose_odd_clenshaw_residual_bound(
            degree=fixture["degree"],
            stage_rows=fixture["stage_inputs"],
            output_row=fixture["output_inputs"],
            coefficient_l1_upper_bound=Fraction(3, 2),
            input_vector_error_norm_upper_bound=Fraction(1, 10**6),
            spectrum_interval=(Fraction(-1, 10), Fraction(1, 2)),
            **fixture["hashes"],
        )
        raise AssertionError("invalid spectrum interval was unexpectedly accepted")
    except ValueError as exc:
        controls.append({
            "name": "spectrum_outside_contraction",
            "status": "ABSTAIN_INVALID_SPECTRUM_BOUND",
            "reason": str(exc),
        })
    return controls


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")
    fixture = _fixture()
    result = fixture["result"]
    negative_controls = _negative_controls(fixture)
    output_dir.mkdir(parents=True, exist_ok=False)
    _plot(output_dir / "odd_factorization_residual_composition.png", result)
    summary = {
        "classification": "SYNTHETIC_D11_ODD_CLENSHAW_RESIDUAL_COMPOSITION",
        "physical_score": None,
        "fixture": {
            key: value for key, value in fixture.items()
            if key not in {"stage_inputs", "output_inputs", "result"}
        },
        "stage_inputs": _json_rationals(fixture["stage_inputs"]),
        "output_inputs": _json_rationals(fixture["output_inputs"]),
        "result": result,
        "negative_controls": negative_controls,
        "theorem_boundary": [
            "For Hermitian 0<=Y<=I, U=4Y(I-Y) and Z=2U-I are contractions.",
            "Two sequential Y-action residuals propagate to Z as 16*e1 + 8*e2 + 2*eU + eZ under ||Y||<=1.",
            "Each Clenshaw recurrence stage doubles the Z-action residual; the final polynomial combination uses it once.",
            "Input-vector error is separately bounded by the exact coefficient L1 upper bound.",
            "The helper composes caller-supplied exact rational upper bounds and hashes; it does not prove a production residual or spectrum receipt.",
        ],
        "method_denominator": {
            "planned": 3, "valid": 1, "failed": 0, "abstained": 2,
        },
        "physical_receipt_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
        },
        "source_hashes": {name: _sha256(ROOT / name) for name in SOURCE_FILES},
        "text_flow": [
            "bind exact operator, coefficients and input bytes by SHA-256",
            "verify external Hermitian spectrum receipt states Y in [0,1]",
            "record each first and second Y action residual plus U/Z arithmetic residual",
            "propagate stage k residual through the Clenshaw recurrence",
            "add final action/combination residual and coefficient-L1 times input-vector error",
            "return an exact rational total with arithmetic-only conditional status",
        ],
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = f"""# Odd-root Clenshaw residual composition

For the shared odd-root factorization, U=4Y(I-Y) and Z=2U-I. If a hashed
external receipt proves that Y is Hermitian with spectrum in [0,1], then U and
Z are Hermitian contractions. For a vector x, let the first computed Y action
have residual norm at most e1 and the second sequential Y action have residual
at most e2. Exact propagation through U and Z gives

||Zhat x - Zx|| <= 16 e1 + 8 e2 + 2 eU + eZ,

where eU and eZ are outward bounds on the arithmetic forming U and Z after
the Y actions. At each Clenshaw recurrence stage, this Z-action contribution
is multiplied by two and added to separate residuals for scaling, subtraction,
coefficient product, and addition. The final combination uses the Z-action
bound once. An input-vector error is separately multiplied by an exact upper
bound on the coefficient L1 norm.

This report uses an exact diagonal Y fixture with spectrum [1/4,1/2] and
synthetic rational residual bounds. The hashes bind fixture descriptions only.
The result is an arithmetic composition rule, not a runtime error measurement:
no canonical lattice stencil, GPU operation, source layout, or production
outward residual receipt is included. D11 remains NOT_READY/UNCERTIFIED.

![Composed odd-root Clenshaw residual bounds](odd_factorization_residual_composition.png)
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifacts = {
        name: _sha256(output_dir / name)
        for name in ("README.md", "summary.json", "odd_factorization_residual_composition.png")
    }
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps(artifacts, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


def _plot(path: Path, result: dict) -> None:
    stage_rows = result["stage_residuals"]
    stages = [row["k"] for row in stage_rows]
    stage_bounds = [
        float(Fraction(row["clenshaw_stage_residual_upper_bound_exact"]))
        for row in stage_rows
    ]
    output_bound = float(Fraction(result["output_residual_upper_bound_exact"]))
    input_term = float(Fraction(result["input_vector_error_contribution_exact"]))
    total = float(Fraction(result["total_output_error_norm_upper_bound_exact"]))
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.5))
    axes[0].bar([str(k) for k in stages], stage_bounds, color="#287b88")
    axes[0].set_yscale("log")
    axes[0].set_xlabel("Clenshaw stage k (descending)")
    axes[0].set_ylabel("exact residual upper bound")
    axes[0].set_title("Y -> U -> Z -> recurrence")
    axes[0].grid(axis="y", alpha=0.2)

    axes[1].bar(
        ["final output", "input error term"],
        [output_bound, input_term],
        color=["#bd5b4e", "#684c9b"],
    )
    axes[1].set_yscale("log")
    axes[1].set_ylabel("exact residual upper bound")
    axes[1].set_title("Final combination and source vector")
    axes[1].grid(axis="y", alpha=0.2)

    axes[2].bar(["total"], [total], color="#86b7bb", width=0.55)
    axes[2].text(0, total, f"{total:.3e}", ha="center", va="bottom", fontsize=9)
    axes[2].set_yscale("log")
    axes[2].set_ylabel("exact output error upper bound")
    axes[2].set_title("Exact rational accumulation")
    axes[2].grid(axis="y", alpha=0.2)
    fig.suptitle("D11 odd-factorized Clenshaw: residual composition only", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    report = build()
    print(json.dumps({
        "classification": report["classification"],
        "report_dir": str(DEFAULT_OUT),
        "degree": report["result"]["degree"],
        "total_output_error_norm_upper_bound_exact": report["result"][
            "total_output_error_norm_upper_bound_exact"
        ],
        "status": report["result"]["status"],
        "physical_score": report["physical_score"],
    }, indent=2, sort_keys=True))
