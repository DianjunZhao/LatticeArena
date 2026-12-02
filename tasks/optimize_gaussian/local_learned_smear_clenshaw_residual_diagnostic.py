"""Verify the Clenshaw residual identity on an exact rational contraction."""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from tasks.optimize_gaussian.local_learned_smear_clenshaw_residual import (
    clenshaw_residual_error_bound,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_clenshaw_residual_20261203_v1"
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_clenshaw_residual.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw_residual_diagnostic.py",
    "tests/test_optimize_local_learned_smear_clenshaw_residual.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _mv(matrix, vector):
    return [sum((a * b for a, b in zip(row, vector)), F(0)) for row in matrix]


def _vadd(left, right):
    return [a + b for a, b in zip(left, right)]


def _vsub(left, right):
    return [a - b for a, b in zip(left, right)]


def _scale(value, vector):
    return [value * item for item in vector]


def _l1(vector):
    return sum((abs(item) for item in vector), F(0))


def _norm2_sq(vector):
    return sum((item * item for item in vector), F(0))


def _fixture() -> dict:
    z = [[F(1, 3), F(1, 6)], [F(1, 6), F(1, 3)]]
    vector = [F(1), F(-1, 2)]
    coefficients = [F(3, 5), F(1, 7), F(-1, 10), F(1, 20), F(-1, 30), F(1, 40)]
    degree = len(coefficients) - 1
    eigenvalues = [F(1, 2), F(1, 6)]
    if max(map(abs, eigenvalues)) > 1:
        raise AssertionError("fixture Z must be a Hermitian contraction")

    # Exact recurrence with deliberately injected rational stage residuals.
    injected = {
        k: [F((-1) ** k, 10 ** (k + 2)), F(1, 10 ** (k + 3))]
        for k in range(1, degree + 1)
    }
    b_next = [F(0), F(0)]
    b_next2 = [F(0), F(0)]
    b_hat = {}
    for k in range(degree, 0, -1):
        current = _vadd(
            _vsub(_scale(F(2), _mv(z, b_next)), b_next2),
            _scale(coefficients[k], vector),
        )
        current = _vadd(current, injected[k])
        b_hat[k] = current
        b_next2, b_next = b_next, current
    output_residual = [F(1, 10000), F(-1, 20000)]
    perturbed_result = _vadd(
        _vadd(_vsub(_mv(z, b_hat[1]), b_hat[2]), _scale(coefficients[0], vector)),
        output_residual,
    )

    # Independent exact polynomial action via T_k(Z)v.
    t_vectors = [vector, _mv(z, vector)]
    for k in range(2, degree + 1):
        t_vectors.append(_vsub(_scale(F(2), _mv(z, t_vectors[-1])), t_vectors[-2]))
    exact_result = [F(0), F(0)]
    for coefficient, t_vector in zip(coefficients, t_vectors):
        exact_result = _vadd(exact_result, _scale(coefficient, t_vector))
    observed_error = _vsub(perturbed_result, exact_result)

    # Verify the algebraic residual transfer identity exactly, not by floats.
    residual_transfer = [F(0), F(0)]
    for k in range(1, degree + 1):
        residual_transfer = _vadd(residual_transfer, _mv(
            _matrix_chebyshev(z, k), injected[k],
        ))
    residual_transfer = _vadd(residual_transfer, output_residual)
    if observed_error != residual_transfer:
        raise AssertionError("exact Clenshaw residual transfer identity failed")

    residual_upper_bounds = [_l1(injected[k]) for k in range(1, degree + 1)]
    output_upper_bound = _l1(output_residual)
    certificate = clenshaw_residual_error_bound(
        residual_upper_bounds, degree=degree,
        output_residual_norm_upper_bound=output_upper_bound,
    )
    radius = F(certificate["total_residual_norm_upper_bound_exact"])
    if _norm2_sq(observed_error) > radius * radius:
        raise AssertionError("rational residual norm bound failed")

    zero_case = clenshaw_residual_error_bound([F(0)] * degree, degree=degree)
    missing_residual = None
    try:
        clenshaw_residual_error_bound([F(0)] * (degree - 1), degree=degree)
    except ValueError as exc:
        missing_residual = str(exc)
    if missing_residual is None:
        raise AssertionError("missing-stage residual ledger must fail closed")

    return {
        "degree": degree,
        "operator_matrix_exact": [[str(item) for item in row] for row in z],
        "operator_eigenvalues_exact": [str(item) for item in eigenvalues],
        "operator_is_symmetric_contraction": True,
        "vector_exact": [str(item) for item in vector],
        "coefficients_exact": [str(item) for item in coefficients],
        "stage_residual_vectors_exact": {
            str(k): [str(item) for item in injected[k]] for k in range(1, degree + 1)
        },
        "stage_residual_l1_upper_bounds_exact": [str(value) for value in residual_upper_bounds],
        "output_residual_vector_exact": [str(item) for item in output_residual],
        "output_residual_l1_upper_bound_exact": str(output_upper_bound),
        "observed_output_error_vector_exact": [str(item) for item in observed_error],
        "observed_output_error_norm2_squared_exact": str(_norm2_sq(observed_error)),
        "certificate": certificate,
        "zero_residual_case": zero_case,
        "missing_residual_negative_control": {
            "status": "ABSTAIN_MISSING_STAGE_RESIDUAL",
            "reason": missing_residual,
        },
        "algebraic_identity_verified_exactly": True,
    }


def _matrix_chebyshev(z, degree: int):
    identity = [[F(1), F(0)], [F(0), F(1)]]
    if degree == 0:
        return identity
    t_previous2 = identity
    t_previous = z
    if degree == 1:
        return t_previous
    for _ in range(2, degree + 1):
        product = [[sum((z[i][k] * t_previous[k][j] for k in range(2)), F(0))
                    for j in range(2)] for i in range(2)]
        current = [[F(2) * product[i][j] - t_previous2[i][j]
                    for j in range(2)] for i in range(2)]
        t_previous2, t_previous = t_previous, current
    return t_previous


def _plot(path: Path, fixture: dict) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.3, 4.9),
                             gridspec_kw={"width_ratios": [1.0, 1.0, 1.2]},
                             constrained_layout=True)
    residuals = [float(F(item)) for item in fixture["stage_residual_l1_upper_bounds_exact"]]
    axes[0].bar(range(1, len(residuals) + 1), residuals, color="#2878A0")
    axes[0].set_xlabel("Clenshaw recurrence stage k")
    axes[0].set_ylabel("outward residual norm upper bound")
    axes[0].set_title("Each stage enters with weight ≤ 1")
    axes[0].grid(axis="y", alpha=0.25)

    observed = float(F(fixture["observed_output_error_norm2_squared_exact"])) ** 0.5
    bound = float(F(fixture["certificate"]["total_residual_norm_upper_bound_exact"]))
    axes[1].bar([0, 1], [observed, bound], color=["#D07A44", "#2878A0"])
    axes[1].set_xticks([0, 1], ["exact rational\nobserved error", "summed residual\nupper bound"])
    axes[1].set_ylabel("2-norm")
    axes[1].set_title("Degree-5 rational fixture")
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].text(0.5, 0.97, "bound ≥ observed", transform=axes[1].transAxes,
                 ha="center", va="top", fontsize=9)

    ax = axes[2]
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("Theorem and production boundary")
    flow = [
        (0.5, 0.83, "Z Hermitian, ||Z||₂ ≤ 1\nall cₖ and input terms covered"),
        (0.5, 0.59, "per-stage residuals rₖ\ninclude apply-Z + arithmetic error"),
        (0.5, 0.35, "output error ≤ Σ ||rₖ||₂ + ||rout||₂\nexact rational accumulation"),
        (0.5, 0.11, "GPU kernel must supply outward residual receipts\nfixture does not certify production"),
    ]
    for i, (cx, cy, label) in enumerate(flow):
        box = FancyBboxPatch((cx - 0.43, cy - 0.075), 0.86, 0.15,
                             boxstyle="round,pad=0.012,rounding_size=0.02",
                             linewidth=1.0,
                             edgecolor="#2878A0" if i < 3 else "#9B2C2C",
                             facecolor="#EAF4F4" if i < 3 else "#FBECEC")
        ax.add_patch(box)
        ax.text(cx, cy, label, ha="center", va="center", fontsize=8)
        if i < len(flow) - 1:
            ax.add_patch(FancyArrowPatch((cx, cy - 0.085),
                                         (cx, flow[i + 1][1] + 0.085),
                                         arrowstyle="-|>", mutation_scale=10,
                                         linewidth=1.0, color="#4A5568"))
    fig.suptitle("D11 Clenshaw recurrence: a posteriori residual envelope", fontsize=13)
    fig.savefig(path, dpi=170)
    plt.close(fig)


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite {output_dir}")
    output_dir.mkdir(parents=True)
    fixture = _fixture()
    rows = [
        {"scenario": "rational_perturbed_recurrence", "planned": 1, "valid": 1,
         "failed": 0, "abstained": 0,
         "observed_error_norm": float(F(fixture["observed_output_error_norm2_squared_exact"])) ** 0.5,
         "certified_error_upper": float(F(fixture["certificate"]["total_residual_norm_upper_bound_exact"]))},
        {"scenario": "exact_zero_residual", "planned": 1, "valid": 1,
         "failed": 0, "abstained": 0, "observed_error_norm": 0.0,
         "certified_error_upper": 0.0},
        {"scenario": "missing_stage_residual", "planned": 1, "valid": 0,
         "failed": 0, "abstained": 1, "observed_error_norm": None,
         "certified_error_upper": None},
    ]
    with (output_dir / "scenario_denominators.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    protocol = {
        "schema": "optimize-d11-clenshaw-residual-bound-v1",
        "classification": "EXACT_RATIONAL_METHOD_FIXTURE_ONLY",
        "physical_score": None,
        "theorem": {
            "operator": "Z=Z† with ||Z||_2<=1",
            "recurrence": "b_k=2 Z b_(k+1)-b_(k+2)+c_k v",
            "residual_definition": "bhat_k=2 Z bhat_(k+1)-bhat_(k+2)+c_k v+r_k",
            "output_identity": "p_hat(Z)v-p(Z)v=sum_(k=1)^d T_k(Z) r_k + r_out",
            "norm_bound": "||output error||_2<=sum_k ||r_k||_2+||r_out||_2",
            "rationale": "spectral theorem gives ||T_k(Z)||_2<=1 for a Hermitian contraction",
        },
        "fixture": fixture,
        "method_denominator": {"planned": 3, "valid": 2, "failed": 0, "abstained": 1},
        "physical_evidence_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
            "reason": "no RunSpec-bound SU(3) input, canonical Y-kernel residual, GPU execution, or independent numerical review",
        },
        "limits": [
            "fixture arithmetic is exact rational and only dimension 2",
            "residual bounds are L1 upper bounds used as conservative 2-norm upper bounds in the fixture",
            "the generic helper only sums caller-supplied rational upper bounds",
            "no binary64/complex128 or GPU rounding bound is generated here",
            "the operator Hermitian-contraction premise and coefficient/input contributions need separate receipts",
            "not a physical score, training result, or D06 bounded-risk comparison",
        ],
        "source_hashes": {name: _sha256(ROOT / name) for name in SOURCE_PATHS},
    }
    (output_dir / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n")
    summary = {
        "schema": protocol["schema"],
        "classification": protocol["classification"],
        "physical_score": None,
        "degree": fixture["degree"],
        "observed_error_norm": rows[0]["observed_error_norm"],
        "residual_sum_upper_bound": rows[0]["certified_error_upper"],
        "error_to_bound_ratio": rows[0]["observed_error_norm"] / rows[0]["certified_error_upper"],
        "method_denominator": protocol["method_denominator"],
        "physical_evidence_denominator": protocol["physical_evidence_denominator"],
    }
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    _plot(output_dir / "clenshaw_residual_envelope.png", fixture)
    readme = f"""# D11 Clenshaw a posteriori residual envelope

This exact-rational CPU fixture derives and checks an a posteriori error bound for the Chebyshev-Clenshaw action. It reads no gauge links, sealed inputs, GPU data or QUDA output. The reported physical score is null.

## Identity

For an exact polynomial p(Z)=sum from k=0 to d of c_k T_k(Z), the recurrence is b_k=2 Z b_(k+1)-b_(k+2)+c_k v, with b_(d+1)=b_(d+2)=0; the output is Z b_1-b_2+c_0 v. Define each stage residual by bhat_k=2 Z bhat_(k+1)-bhat_(k+2)+c_k v+r_k. Recurrence expansion gives the exact error identity p_hat(Z)v-p(Z)v=sum from k=1 to d T_k(Z)r_k+r_out. If Z is Hermitian and ||Z||₂≤1, spectral calculus gives ||T_k(Z)||₂≤1, hence ||output error||₂≤sum_k ||r_k||₂+||r_out||₂.

The helper accepts only nonnegative exact rational upper bounds and sums them as Fractions. In the degree-{fixture['degree']} fixture, the exact 2×2 operator has eigenvalues {fixture['operator_eigenvalues_exact']}. Deliberately injected recurrence residuals and a final output residual give observed exact error norm {summary['observed_error_norm']:.8g}; the sum of L1 residual bounds is {summary['residual_sum_upper_bound']:.8g}, {1/summary['error_to_bound_ratio']:.3g} times larger. The full rational vectors and squared norm are stored in protocol.json; the stage-by-stage transfer identity is checked with exact Fraction arithmetic. A missing stage residual returns abstention. Scenario denominator is 3/2/0/1.

![D11 Clenshaw stage residuals and certified envelope](clenshaw_residual_envelope.png)

The left panel shows the injected per-stage residual bounds. The middle panel compares the exact observed error with their sum. The right panel states the Hermitian-contraction assumption and the missing production receipt. Source hashes are 3/3 and artifact hashes are listed in artifact_hashes.json.

## What remains unproven

The theorem can support a production arithmetic certificate only if each stage supplies an outward upper bound on its Euclidean residual relative to the canonical exact operator and exact coefficients. A production residual must include matrix-free Y/application error, all recurrence additions and scalar coefficient conversion, and input-vector uncertainty. The selected Bernstein root maps Z=2B_i(Y)-I; its Hermitian contraction property depends on a source-bound proof that 0<=Y<=I and exact/equivalent Bernstein block construction. This report tests none of those hardware or source premises: its dimension-2 operator and vectors are rational fixtures, and its residual bounds are exact only for that fixture. D11 and D06 remain NOT_READY/UNCERTIFIED, physical_score=null, sealed inputs closed.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifacts = sorted(path for path in output_dir.iterdir() if path.is_file())
    (output_dir / "artifact_hashes.json").write_text(json.dumps(
        {"artifacts": {path.name: _sha256(path) for path in artifacts}},
        indent=2, sort_keys=True) + "\n")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(build(args.output), indent=2))


if __name__ == "__main__":
    main()
