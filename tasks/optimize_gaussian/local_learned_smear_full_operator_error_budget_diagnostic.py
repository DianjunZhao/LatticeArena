"""Synthetic, exact-rational D11 root-to-Gaussian error-budget exercise."""
from __future__ import annotations

import csv
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .local_learned_smear_clenshaw import bernstein_sqrt_chebyshev_coefficients
from .local_learned_smear_full_operator_error_budget import (
    bernstein_sqrt_error_components,
    compose_uniform_clenshaw_residual_bound,
    propagate_factorized_d11_operator_error,
    propagate_fixed_neumann_factorized_d11_operator_error,
)
from .local_learned_smear_rational_sqrt import fixed_neumann_root_error_upper


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / (
    "tasks/optimize_gaussian/"
    "local_learned_smear_full_operator_error_budget_20261203_v3"
)
SOURCE_FILES = (
    "tasks/optimize_gaussian/local_learned_smear_full_operator_error_budget.py",
    "tasks/optimize_gaussian/local_learned_smear_full_operator_error_budget_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw.py",
    "tasks/optimize_gaussian/local_learned_smear_fixed_neumann.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_residual.py",
    "tasks/optimize_gaussian/local_learned_smear_rational_sqrt.py",
    "tests/test_optimize_local_learned_smear_full_operator_error_budget.py",
)


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _file_sha256(path: Path) -> str:
    return _sha256(path.read_bytes())


def _qtext(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _canonical_hash(value: object) -> str:
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return _sha256(encoded)


def _residual_fixture(degree: int) -> tuple[list[dict], dict]:
    """Artificial scalar-identity residual operators; exact uniform norms."""
    eps = Fraction(1, 10**14)
    rows = []
    for k in range(degree, 0, -1):
        rows.append({
            "k": k,
            "residuals": {
                "y_first_action": eps,
                "y_second_action": eps / 2,
                "u_arithmetic": eps / 4,
                "z_arithmetic": eps / 8,
                "clenshaw_double": eps / 16,
                "clenshaw_subtract": eps / 32,
                "coefficient_product": eps / 64,
                "clenshaw_add": eps / 128,
            },
        })
    output = {
        "y_first_action": eps,
        "y_second_action": eps / 2,
        "u_arithmetic": eps / 4,
        "z_arithmetic": eps / 8,
        "output_subtract": eps / 16,
        "coefficient_product": eps / 32,
        "output_add": eps / 64,
    }
    return rows, output


def _one_degree(degree: int) -> dict:
    residual_rows, output_row = _residual_fixture(degree)
    coefficients = bernstein_sqrt_chebyshev_coefficients(degree)
    operator_payload = {"Y": [["1/4", "0"], ["0", "3/4"]], "field": "synthetic"}
    controls_payload = {
        "D0": ["1/4", "1/3"], "D1": ["1/5", "2/5"],
        "D2": ["1/2", "2/3"], "D3": ["3/5", "4/5"], "D4": "I",
    }
    spectrum_payload = {"hermitian": True, "interval": ["0", "1"], "synthetic": True}
    factorization_payload = {
        "R0=(I-Y)^2; R1=(I-Y)S; R2=sqrt(6)Y(I-Y); R3=YS; R4=Y^2",
        "S=sqrt(4Y(I-Y)); K=(I-Y)D1(I-Y)+YD3Y",
        "controls in [0,1]; degree-four Bernstein partition; D4=I",
    }
    gaussian_payload = {"G_norm_upper": "8/5", "synthetic": True}
    coefficient_payload = [_qtext(value) for value in coefficients]
    hashes = {
        "operator_hash": _canonical_hash(operator_payload),
        "controls_hash": _canonical_hash(controls_payload),
        "factorization_receipt_sha256": _canonical_hash(sorted(factorization_payload)),
        "residual_receipt_sha256": _canonical_hash({
            "stage_rows": [[row["k"], {key: _qtext(val) for key, val in row["residuals"].items()}]
                           for row in residual_rows],
            "output_row": {key: _qtext(val) for key, val in output_row.items()},
            "scope": "uniform_operator_norm",
        }),
        "spectrum_receipt_sha256": _canonical_hash(spectrum_payload),
        "gaussian_receipt_sha256": _canonical_hash(gaussian_payload),
    }
    coefficient_hash = _canonical_hash(coefficient_payload)
    clenshaw = compose_uniform_clenshaw_residual_bound(
        degree=degree,
        stage_rows=residual_rows,
        output_row=output_row,
        residual_bound_scope="uniform_operator_norm",
        operator_hash=hashes["operator_hash"],
        coefficient_hash=coefficient_hash,
        residual_receipt_sha256=hashes["residual_receipt_sha256"],
        spectrum_receipt_sha256=hashes["spectrum_receipt_sha256"],
        spectrum_interval=(Fraction(0), Fraction(1)),
    )
    approximation = bernstein_sqrt_error_components(degree)
    e_clenshaw = Fraction(clenshaw["uniform_Clenshaw_operator_error_upper_exact"])
    e_implementation = (approximation["binary64_coefficient_conversion_error"]
                         + e_clenshaw)
    e_root = approximation["bernstein_scalar_approximation_error"] + e_implementation
    root_parts = {
        **approximation,
        "uniform_Clenshaw_runtime_residual": Fraction(
            clenshaw["uniform_Clenshaw_operator_error_upper_exact"]
        ),
        "total_shared_root_error": e_root,
    }
    tiny = Fraction(1, 10**13)
    direct_terms = {
        name: {
            "root_error": tiny,
            "control_error": tiny / 2,
            "sandwich_arithmetic_error": tiny / 4,
        }
        for name in ("R0", "R2", "R4")
    }
    full = propagate_factorized_d11_operator_error(
        direct_terms=direct_terms,
        shared_root_approximation_error=approximation["bernstein_scalar_approximation_error"],
        shared_root_implementation_error=e_implementation,
        y_operator_error=tiny,
        d1_control_error=tiny / 2,
        d3_control_error=tiny / 2,
        k_arithmetic_error=tiny / 4,
        odd_sandwich_arithmetic_error=tiny / 4,
        p_accumulation_error=tiny / 2,
        gaussian_norm_upper=Fraction(8, 5),
        gaussian_operator_error=tiny,
        g2_application_arithmetic_error=tiny / 2,
        outer_sandwich_arithmetic_error=tiny,
        uniform_bound_scope="uniform_operator_norm",
        operator_hash=hashes["operator_hash"],
        controls_hash=hashes["controls_hash"],
        factorization_receipt_sha256=hashes["factorization_receipt_sha256"],
        residual_receipt_sha256=hashes["residual_receipt_sha256"],
        spectrum_receipt_sha256=hashes["spectrum_receipt_sha256"],
        gaussian_receipt_sha256=hashes["gaussian_receipt_sha256"],
    )
    return {
        "degree": degree,
        "root_components_exact": {key: _qtext(val) for key, val in root_parts.items()},
        "clenshaw_residual": clenshaw,
        "full_operator_error_budget": full,
        "synthetic_receipt_payload_hashes": hashes,
        "coefficient_hash": coefficient_hash,
    }


def _fixed_neumann_bridge(reference: dict) -> dict:
    """Exercise recurrence residual -> full sandwich composition end-to-end."""
    iterations = 4
    eps = Fraction(1, 10**14)
    stage_residuals = [eps, eps / 2, eps / 4]
    output_residual = eps / 8
    base = reference["full_operator_error_budget"]
    residual_hash = _canonical_hash({
        "method": "fixed_neumann_Q_m",
        "iterations": iterations,
        "stage_residuals_exact": [_qtext(value) for value in stage_residuals],
        "output_residual_exact": _qtext(output_residual),
        "input_error_exact": "0/1",
        "scope": "uniform_operator_norm",
        "synthetic_delta_identity_fixture": True,
    })
    tiny = Fraction(1, 10**13)
    result = propagate_fixed_neumann_factorized_d11_operator_error(
        iterations=iterations,
        stage_residuals=stage_residuals,
        output_residual=output_residual,
        input_error=0,
        uniform_bound_scope="uniform_operator_norm",
        direct_terms={
            name: {
                "root_error": tiny,
                "control_error": tiny / 2,
                "sandwich_arithmetic_error": tiny / 4,
            }
            for name in ("R0", "R2", "R4")
        },
        y_operator_error=tiny,
        d1_control_error=tiny / 2,
        d3_control_error=tiny / 2,
        k_arithmetic_error=tiny / 4,
        odd_sandwich_arithmetic_error=tiny / 4,
        p_accumulation_error=tiny / 2,
        gaussian_norm_upper=Fraction(8, 5),
        gaussian_operator_error=tiny,
        g2_application_arithmetic_error=tiny / 2,
        outer_sandwich_arithmetic_error=tiny,
        operator_hash=base["operator_hash"],
        controls_hash=base["controls_hash"],
        factorization_receipt_sha256=base["factorization_receipt_sha256"],
        residual_receipt_sha256=residual_hash,
        spectrum_receipt_sha256=base["spectrum_receipt_sha256"],
        gaussian_receipt_sha256=base["gaussian_receipt_sha256"],
    )
    return {
        "method": "fixed Neumann m=4",
        "synthetic_root_residual_receipt_sha256": residual_hash,
        "full_operator_budget": result,
    }


def _single_vector_negative_control() -> dict:
    rows, output = _residual_fixture(1)
    digest = _canonical_hash("single-vector-only residual ledger")
    try:
        compose_uniform_clenshaw_residual_bound(
            degree=1,
            stage_rows=rows,
            output_row=output,
            residual_bound_scope="single_vector_2norm",
            operator_hash=_canonical_hash("Y"),
            coefficient_hash=_canonical_hash("coefficients"),
            residual_receipt_sha256=digest,
            spectrum_receipt_sha256=_canonical_hash("spectrum"),
            spectrum_interval=(Fraction(0), Fraction(1)),
        )
    except ValueError as exc:
        return {"status": "ABSTAIN_SINGLE_VECTOR_BOUND_NOT_UNIFORM", "reason": str(exc)}
    raise AssertionError("a single-vector residual was incorrectly accepted as uniform")


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")
    degrees = (4, 8, 16, 32, 64, 128)
    rows = [_one_degree(degree) for degree in degrees]
    fixed_neumann = _fixed_neumann_bridge(rows[0])
    negative = _single_vector_negative_control()
    output_dir.mkdir(parents=True, exist_ok=False)
    _plot(output_dir / "root_to_gaussian_error_budget.png", rows, fixed_neumann)

    csv_rows = []
    for row in rows:
        budget = row["full_operator_error_budget"]
        root = row["root_components_exact"]
        csv_rows.append({
            "degree": row["degree"],
            "bernstein_root_bias": float(Fraction(root["bernstein_scalar_approximation_error"])),
            "coefficient_conversion": float(Fraction(root["binary64_coefficient_conversion_error"])),
            "clenshaw_uniform_residual": float(Fraction(root["uniform_Clenshaw_runtime_residual"])),
            "shared_root_total": float(Fraction(root["total_shared_root_error"])),
            "P_operator_error_upper": budget["P_operator_error_upper_exact"],
            "G2_P_G2_operator_error_upper": budget["G2_P_G2_operator_error_upper_exact"],
        })
    with (output_dir / "degree_error_budget.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(csv_rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(csv_rows)

    text_flow = [
        "source-bound Hermitian Y spectrum [0,1] + degree-d exact Bernstein root polynomial",
        "Bernstein scalar approximation + binary64 coefficient conversion + uniform Clenshaw stage residuals -> shared-root operator error eS",
        "fixed-Neumann m=4 recurrence residuals -> exact root operator bound -> same shared-root/full-smear reducer",
        "fixed-Neumann adapter rejects nonzero incoming-vector error because that is not an induced root-operator residual",
        "R0/R2/R4 root-control sandwiches -> direct error sum",
        "Y and D1/D3 residuals -> K error; eS and K -> odd S K S error",
        "direct sum + odd term + P accumulation -> ||P_hat-P||",
        "G residual + G2 arithmetic -> ||G_hat^2-G^2||",
        "telescoping outer product -> ||G_hat^2 P_hat G_hat^2-G^2 P G^2||",
        "any fixed-vector-only residual, missing uniform scope, source, or proof -> ABSTAIN",
        "this diagnostic is synthetic; production status remains NOT_READY/UNCERTIFIED and physical_score=null",
    ]
    summary = {
        "schema": "d11-full-operator-error-budget-diagnostic-v1",
        "classification": "SYNTHETIC_EXACT_RATIONAL_METHOD_FIXTURE",
        "physical_score": None,
        "production_status": "NOT_READY/UNCERTIFIED",
        "data_access": "none; no gauge, propagator, holdout, sealed, GPU, or QUDA data",
        "synthetic_residual_scope": "each scalar residual is an artificial delta*I operator bound, hence uniform only inside this manufactured fixture",
        "interpretation": "conditional algebra composition; no production residual or source proof has been supplied",
        "degrees": rows,
        "negative_control": negative,
        "fixed_neumann_full_operator_bridge": fixed_neumann,
        "method_denominator": {"planned": 8, "valid": 7, "failed": 0, "abstained": 1},
        "physical_receipt_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "text_flow": text_flow,
        "source_hashes": {name: _file_sha256(ROOT / name) for name in SOURCE_FILES},
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    lines = [
        "# D11 root-to-Gaussian operator-error budget",
        "",
        "**Synthetic conditional method fixture only.** No production gauge data, propagators, held-out/sealed split, GPU or QUDA input was read. `physical_score=null`; production remains `NOT_READY/UNCERTIFIED`.",
        "",
        "## Why a uniform residual receipt is required",
        "",
        "The prior odd-Clenshaw fixture propagates 2-norm residuals for a supplied vector. Those values do not establish an operator-norm bound over all inputs. The new reducer therefore accepts only an explicitly scoped `uniform_operator_norm` ledger. A single-vector ledger is a negative control and returns `ABSTAIN`; a hash and scope string still do not prove that a real receipt is true or outward-rounded.",
        "",
        "## Propagation",
        "",
        "For `U=4Y(I-Y)`, `Z=2U-I` and Hermitian `0<=Y<=I`, the per-stage uniform residual bound is `eZ=16 eY1 + 8 eY2 + 2 eU + eZarith`; each Clenshaw recurrence stage contributes `2 eZ` plus its separately supplied arithmetic terms, and the final combination contributes `eZ` once. The exact shared-root error is then",
        "",
        "```text",
        "eS = Bernstein sqrt approximation + binary64 coefficient conversion + uniform Clenshaw residual sum",
        "eK <= 4 eY + 2 eY^2 + (d1+d3)(1+eY) + eK_arithmetic",
        "e(S K S) <= eI(1+eK)(2+eI) + eK + 2 eQ + eodd_arithmetic",
        "eP = sum_{R0,R2,R4}(2 eR + eR^2 + dD(1+eR) + esandwich) + e(SKS) + eP_accumulation",
        "eH <= eG(2 g + eG) + eG2_arithmetic,   g <= 8/5",
        "e(H P H) <= eH(1+eP)(g^2+eH) + g^2 eP(g^2+eH) + g^2 eH + eouter_arithmetic",
        "```",
        "",
        "The outer telescoping step also assumes the exact degree-four Bernstein partition establishes `||P||<=1` (controls in `[0,1]`, `D4=I`). This is a receipt precondition; the reducer does not infer it from arbitrary numbers.",
        "The odd-term formula keeps the exact lower Bernstein polynomial `Q` separate from its coefficient/runtime perturbation, avoiding a spurious quadratic factor in the approximation bias.",
        "",
        "The fixed-Neumann m=4 adapter now connects its recurrence identity `r_out + U Σ_j E^(m−1−j) r_j` to the same `P` and `G²PG²` reducer. It requires zero incoming-vector error so the composed quantity remains an induced root operator-norm bound; upstream `Y/G` vector errors stay in their own ledger. The bridge uses artificial scalar-identity residuals, so it proves API composition only. For this fixture, the root approximation bound is `" + _qtext(fixed_neumann_root_error_upper(4)) + "` and the complete Gaussian sandwich bound is `" + fixed_neumann["full_operator_budget"]["G2_P_G2_operator_error_upper_exact"] + "`; neither is a measured runtime receipt or a production threshold.",
        "",
        "## Text flow and plot",
        "",
        "```text",
        *[f"{index + 1}. {item}" for index, item in enumerate(text_flow)],
        "```",
        "",
        "The left panel separates exact-polynomial root approximation `eQ`, coefficient conversion and synthetic uniform Clenshaw residuals across degree, and marks the fixed-Neumann m=4 root/full-chain fixture at the same 8-action root budget as Bernstein degree 4. The right panel shows the nested terms at degree 128. Under this illustrative ledger the final Bernstein bound falls below one only by degree 128; that is a scale diagnostic, not a pass threshold. The plotted values are exact-rational outputs converted to float for display; they are neither measured hardware errors nor calibrated acceptance criteria.",
        "",
        "![Synthetic D11 root-to-Gaussian operator error budget](root_to_gaussian_error_budget.png)",
        "",
        "`degree_error_budget.csv` contains the plotted values. `summary.json` preserves exact rational endpoints, receipt hashes, theorem preconditions, denominator and source hashes. The hashes bind only this synthetic payload. `NOT_READY/UNCERTIFIED` and `physical_score=null` remain unchanged.",
        "",
        "## Remaining evidence boundary",
        "",
        "A production implementation still needs a reviewed canonical `Y` stencil and source/layout identity; independent Hermitian spectrum and Bernstein-partition proofs; per-stage outward **uniform operator-norm** receipts including fused operations, reductions and overflow; direct-root and `K` construction receipts; both `G²` applications; and an independently reviewed whole-chain `epsilon_num` bound. Then run a source-bound CPU reader and authorized GPU smoke. Only after the separate D04 reference and D06 paired-block gates close can this arithmetic budget accompany physical risk and cost comparisons.",
    ]
    (output_dir / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    artifacts = {
        name: _file_sha256(output_dir / name)
        for name in ("README.md", "summary.json", "degree_error_budget.csv", "root_to_gaussian_error_budget.png")
    }
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps(artifacts, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


def _plot(path: Path, rows: list[dict], fixed_neumann: dict) -> None:
    degrees = [row["degree"] for row in rows]
    root_values = [row["root_components_exact"] for row in rows]
    bias = [float(Fraction(item["bernstein_scalar_approximation_error"])) for item in root_values]
    coeff = [float(Fraction(item["binary64_coefficient_conversion_error"])) for item in root_values]
    clenshaw = [float(Fraction(item["uniform_Clenshaw_runtime_residual"])) for item in root_values]
    root = [float(Fraction(item["total_shared_root_error"])) for item in root_values]
    final = [float(Fraction(row["full_operator_error_budget"]["G2_P_G2_operator_error_upper_exact"]))
             for row in rows]
    chosen = rows[-1]
    budget = chosen["full_operator_error_budget"]
    odd = Fraction(budget["odd_factorization"]["odd_sandwich_error_upper_exact"])
    direct = Fraction(budget["direct_sandwich_sum_error_upper_exact"])
    p_acc = Fraction(budget["P_accumulation_error_upper_exact"])
    p_total = Fraction(budget["P_operator_error_upper_exact"])
    outer = {key: Fraction(value)
             for key, value in budget["gaussian_outer"]["G2_P_G2_error_terms_exact"].items()}

    fig, axes = plt.subplots(1, 2, figsize=(14, 5.7))
    ax = axes[0]
    ax.plot(degrees, bias, marker="o", label="Bernstein scalar approximation")
    ax.plot(degrees, coeff, marker="s", label="binary64 coefficient conversion")
    ax.plot(degrees, clenshaw, marker="^", label="synthetic uniform Clenshaw residual")
    ax.plot(degrees, root, marker="D", linewidth=2.2, label="combined shared-root bound")
    ax.plot(degrees, final, marker="x", linewidth=2.2, label=r"final $G^2 P G^2$ bound")
    fixed_root = Fraction(
        fixed_neumann["full_operator_budget"]["fixed_neumann_root"]
        ["total_shared_root_error_upper_exact"]
    )
    fixed_final = Fraction(
        fixed_neumann["full_operator_budget"]["G2_P_G2_operator_error_upper_exact"]
    )
    ax.scatter([4], [float(fixed_root)], marker="*", s=125, color="#7b2cbf",
               edgecolor="black", linewidth=0.4,
               label="fixed-Neumann m=4 shared-root bound")
    ax.scatter([4], [float(fixed_final)], marker="P", s=65, color="#f28e2b",
               edgecolor="black", linewidth=0.4,
               label=r"fixed-Neumann m=4 full $G^2 P G^2$ bound")
    ax.set_yscale("log")
    ax.set_xlabel("Bernstein square-root degree")
    ax.set_ylabel("absolute operator-norm error upper bound")
    ax.set_title("Approximation bounds and fixed-Neumann bridge")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8)
    ax.text(0.02, 0.03, "illustrative uniform residuals; not measured", transform=ax.transAxes, fontsize=8)

    ax = axes[1]
    labels = ["direct\nR0/R2/R4", "odd\nS K S", "P\naccumulation", "P total",
              "outer left\nG²", "outer P", "outer right\nG²", "outer\narithmetic", "final"]
    values = [float(direct), float(odd), float(p_acc), float(p_total),
              float(outer["left_G2_error_exact"]), float(outer["P_error_exact"]),
              float(outer["right_G2_error_exact"]), float(outer["outer_arithmetic_error_exact"]),
              float(Fraction(budget["G2_P_G2_operator_error_upper_exact"]))]
    colors = ["#5470c6", "#91cc75", "#fac858", "#ee6666",
              "#73c0de", "#3ba272", "#fc8452", "#9a60b4", "#ea7ccc"]
    ax.bar(range(len(labels)), values, color=colors)
    ax.set_yscale("log")
    ax.set_xticks(range(len(labels)), labels, fontsize=8)
    ax.set_ylabel("absolute operator-norm error contribution")
    ax.set_title("Composition at degree 128 (nested stages)")
    ax.grid(True, axis="y", which="both", alpha=0.25)
    ax.text(0.02, 0.03, "bars are stage bounds, not additive across nested rows", transform=ax.transAxes, fontsize=8)
    fig.suptitle("D11 conditional exact-rational error propagation", fontsize=14)
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    result = build()
    print(json.dumps({
        "output": str(DEFAULT_OUT),
        "status": result["production_status"],
        "method_denominator": result["method_denominator"],
        "physical_receipt_denominator": result["physical_receipt_denominator"],
    }, indent=2))
