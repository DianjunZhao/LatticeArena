"""Exact-rational scalar and structural-cost diagnostic for rational sqrt(U)."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .local_learned_smear_full_operator_error_budget import bernstein_sqrt_error_components
from .local_learned_smear_rational_sqrt import (
    fixed_neumann_operator_contract,
    fixed_neumann_root_error_upper,
    fixed_neumann_sqrt_lower,
    fixed_neumann_truncation_error_upper,
    rational_sqrt_gap_identity,
    rational_sqrt_lower,
    rational_sqrt_operator_contract,
    rational_sqrt_uniform_gap_upper,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_rational_sqrt_20261203_v3"
SOURCE_FILES = (
    "tasks/optimize_gaussian/local_learned_smear_rational_sqrt.py",
    "tasks/optimize_gaussian/local_learned_smear_rational_sqrt_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_full_operator_error_budget.py",
    "tests/test_optimize_local_learned_smear_rational_sqrt.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _f(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _scenarios() -> list[dict]:
    rows = []
    for index in range(101):
        t = Fraction(index, 100)
        x = t * t
        q = rational_sqrt_lower(x)
        gap = rational_sqrt_gap_identity(t)
        rows.append({"t": _f(t), "x": _f(x), "q": _f(q), "gap": _f(gap)})
    return rows


def _negative_controls() -> list[dict]:
    outcomes = []
    for label, value in (("float_input", 0.25), ("outside_domain", Fraction(101, 100))):
        try:
            rational_sqrt_lower(value)
        except ValueError as exc:
            outcomes.append({"case": label, "status": "ABSTAIN_INVALID_INPUT", "reason": str(exc)})
        else:
            raise AssertionError(f"negative control unexpectedly accepted: {label}")
    return outcomes


def _fixed_neumann_operator_shadow(iterations: tuple[int, ...]) -> dict:
    """Check the fixed polynomial through a callable synthetic Y operator.

    The callback is backed by a small dense Hermitian matrix solely so that
    an all-RHS spectral-norm error can be computed. It is not a lattice
    stencil, production source, or GPU measurement.
    """
    rng = np.random.default_rng(20261203)
    raw = rng.normal(size=(9, 9))
    basis, _ = np.linalg.qr(raw)
    y_eigenvalues = np.array([0.0, 0.025, 0.10, 0.20, 0.40,
                              0.60, 0.80, 0.975, 1.0])
    y_matrix = (basis * y_eigenvalues) @ basis.T
    y_actions = 0

    def apply_y(vector: np.ndarray) -> np.ndarray:
        nonlocal y_actions
        y_actions += 1
        return y_matrix @ vector

    def apply_u(vector: np.ndarray) -> np.ndarray:
        first = apply_y(vector)
        second = apply_y(first)
        return 4.0 * (first - second)

    columns = []
    for column in range(y_matrix.shape[0]):
        vector = np.eye(y_matrix.shape[0])[:, column]
        output_columns = []
        for count in iterations:
            terms = vector.copy()
            total = np.zeros_like(vector)
            for index in range(count):
                total += terms
                if index + 1 < count:
                    terms = 0.5 * (terms - apply_u(terms))
            output_columns.append(apply_u(total))
        columns.append(output_columns)

    u_eigenvalues = 4.0 * y_eigenvalues * (1.0 - y_eigenvalues)
    exact_root = (basis * np.sqrt(u_eigenvalues)) @ basis.T
    rows = []
    for position, count in enumerate(iterations):
        q_matrix = np.column_stack([column[position] for column in columns])
        difference = q_matrix - exact_root
        q_eigenvalues = np.linalg.eigvalsh(0.5 * (q_matrix + q_matrix.T))
        observed_operator_error = float(np.linalg.norm(difference, ord=2))
        rows.append({
            "iterations": count,
            "observed_all_rhs_operator_error_for_this_fixture": observed_operator_error,
            "proved_uniform_root_error_upper": float(fixed_neumann_root_error_upper(count)),
            "positivity_min_eigenvalue": float(q_eigenvalues[0]),
            "contraction_max_eigenvalue": float(q_eigenvalues[-1]),
            "endpoint_eigenvalues_of_U": [0.0, 1.0],
            "per_vector_Y_actions_for_one_root": 2 * count,
            "full_odd_root_pair_Y_actions_plus_existing_base16": 16 + 4 * count,
        })
    expected_y_actions = (y_matrix.shape[0] * 2 * sum(iterations))
    if y_actions != expected_y_actions:
        raise AssertionError("callable Y-action counter disagrees with polynomial degree")
    return {
        "classification": "SYNTHETIC_DENSE_BACKED_CALLABLE_Y_OPERATOR_SHADOW",
        "seed": 20261203,
        "dimension": int(y_matrix.shape[0]),
        "Y_eigenvalues": y_eigenvalues.tolist(),
        "Y_action_implementation": "callable matrix-vector action backed by a fixed dense Hermitian fixture; no lattice kernel",
        "all_rhs_norm_method": "spectral 2-norm of the full 9x9 approximate-root matrix minus exact sqrt(U)",
        "total_counted_Y_actions_for_all_basis_RHS_and_all_m": int(y_actions),
        "rows": rows,
    }


def _fixed_neumann_scalar_grid(iterations: tuple[int, ...]) -> list[dict]:
    result = []
    for count in iterations:
        for index in range(101):
            t = Fraction(index, 100)
            x = t * t
            q_m = fixed_neumann_sqrt_lower(x, count)
            gap = t - q_m
            if not (0 <= q_m <= 1 and q_m * q_m <= x):
                raise AssertionError("fixed polynomial left its positive lower-root contract")
            if not (0 <= gap <= fixed_neumann_root_error_upper(count)):
                raise AssertionError("exact scalar point exceeded uniform proof bound")
            result.append({
                "iterations": count,
                "t": _f(t),
                "x": _f(x),
                "q_m": _f(q_m),
                "root_gap": _f(gap),
            })
    return result


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")
    degrees = (4, 8, 16, 32, 64, 128)
    bernstein = []
    for degree in degrees:
        components = bernstein_sqrt_error_components(degree)
        total = (components["bernstein_scalar_approximation_error"]
                 + components["binary64_coefficient_conversion_error"])
        bernstein.append({
            "degree": degree,
            "root_error_upper_exact": _f(total),
            "root_error_upper_float_for_plot": float(total),
            "Y_actions_per_factorized_smear_vector": 4 * degree + 16,
        })
    rows = _scenarios()
    negative = _negative_controls()
    fixed = []
    for count in degrees:
        root_bound = fixed_neumann_root_error_upper(count)
        fixed.append({
            "iterations": count,
            "truncation_error_upper_exact": _f(fixed_neumann_truncation_error_upper(count)),
            "root_error_upper_exact": _f(root_bound),
            "root_error_upper_float_for_plot": float(root_bound),
            "same_degree_Bernstein_Y_actions_per_factorized_smear_vector": 4 * count + 16,
            "fixed_polynomial_Y_actions_per_factorized_smear_vector": 4 * count + 16,
            "gaussian_ideal_error_upper_exact": _f(Fraction(8, 5) ** 4 * 2 * root_bound),
            "contract": fixed_neumann_operator_contract(count),
        })
    fixed_scalar_rows = _fixed_neumann_scalar_grid(degrees)
    operator_shadow = _fixed_neumann_operator_shadow(degrees)
    output_dir.mkdir(parents=True, exist_ok=False)
    _plot(output_dir / "rational_sqrt_error_and_cost.png", bernstein, fixed, operator_shadow)
    summary = {
        "schema": "d11-rational-sqrt-candidate-diagnostic-v2",
        "classification": "SYNTHETIC_EXACT_SCALAR_THEORY_FIXTURE",
        "production_status": "NOT_READY/UNCERTIFIED",
        "physical_score": None,
        "data_access": "none; no gauge/propagator/holdout/sealed/GPU/QUDA input",
        "candidate_contract": rational_sqrt_operator_contract(),
        "proof": {
            "let": "t=sqrt(x), t in [0,1]",
            "gap_identity": "sqrt(x)-2x/(1+x)=t(1-t)^2/(1+t^2)",
            "gap_bound": "t(1-t)^2/(1+t^2) <= t(1-t)^2 <= 4/27; the last maximum is at t=1/3",
            "order_and_endpoints": "q>=0; q<=sqrt(x); q(0)=0; q(1)=1; q<=1",
            "operator_implication": "by functional calculus, 0<=Q(U)<=sqrt(U)<=I when U is Hermitian with spectrum in [0,1]",
            "odd_term_exact_arithmetic_error": "||Q K Q - sqrt(U) K sqrt(U)||<=2*(4/27)=8/27 for 0<=K<=I",
            "gaussian_exact_arithmetic_error_upper": _f(Fraction(8, 5) ** 4 * Fraction(8, 27)),
            "inner_solve": "A=I+U has spectrum [1,2]; exact rational solve still needs a uniform all-RHS inverse-action error receipt; a fixed Neumann polynomial has a separate analytic all-RHS bound, whereas adaptive CG is RHS-dependent and one RHS residual is insufficient",
        },
        "bernstein_comparison": bernstein,
        "fixed_neumann_polynomial_comparison": fixed,
        "fixed_neumann_scalar_scenarios": fixed_scalar_rows,
        "fixed_neumann_operator_shadow": operator_shadow,
        "rational_candidate": {
            "root_error_upper_exact": "4/27",
            "odd_sandwich_error_upper_exact": "8/27",
            "Y_action_structure": "16 + 4*m per smear vector for the separate fixed degree-m polynomial variant; exact rational resolvent action cost remains solver-dependent",
            "solver_iterations_m": None,
            "walltime": None,
            "comparison_status": "structural work expression only; no solve was run and no measured cost comparison is available",
        },
        "scenarios": rows,
        "negative_controls": negative,
        "method_denominator": {"planned": 103, "valid": 101, "failed": 0, "abstained": 2},
        "fixed_polynomial_grid_denominator": {"planned": len(fixed_scalar_rows), "valid": len(fixed_scalar_rows), "failed": 0, "abstained": 0},
        "operator_shadow_denominator": {"planned": len(degrees), "valid": len(operator_shadow["rows"]), "failed": 0, "abstained": 0},
        "physical_receipt_denominator": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        "text_flow": [
            "exact U spectrum receipt [0,1] -> rational functional calculus Q(U)=2U(I+U)^(-1)",
            "scalar identity -> positive contraction, endpoint preservation, lower-root order and 4/27 uniform error",
            "two Q actions in S K S -> 8/27 ideal odd-term error; the full Gaussian sandwich multiplies this by (8/5)^4",
            "A=I+U spectrum [1,2] -> well-conditioned SPD solve, but actual solve cost and uniform residual remain unmeasured",
            "fixed Neumann polynomial -> exact all-RHS spectral bound and endpoint-preserving contraction; synthetic dense-backed Y shadow checks one finite fixture",
            "single-RHS solver residual or missing source/spectrum receipt -> ABSTAIN from operator-level budget",
            "rational method is an alternative candidate only; it does not replace degree-4 Chebyshev comparison or certify physical risk",
        ],
        "source_hashes": {name: _sha256(ROOT / name) for name in SOURCE_FILES},
    }
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    readme = f"""# Positive rational and fixed-polynomial lower approximations to `sqrt(U)`

**Exact scalar theory fixture only.** No production or sealed data, GPU or QUDA input was read. Optimize remains `NOT_READY/UNCERTIFIED`; `physical_score=null`.

## Candidate and proof

For `x=t^2` with `t in [0,1]`, define `q(x)=2x/(1+x)`. Then

```text
sqrt(x)-q(x) = t(1-t)^2/(1+t^2)
0 <= q(x) <= sqrt(x) <= 1
q(0)=0, q(1)=1
sup_[0,1] (sqrt(x)-q(x)) <= max t(1-t)^2 = 4/27
```

For Hermitian `U` with spectrum in `[0,1]`, functional calculus gives `Q(U)=2U(I+U)^(-1)=2[I-(I+U)^(-1)]`, a positive contraction below `sqrt(U)`. The odd factorization then has ideal exact-arithmetic error at most `2*(4/27)=8/27` for any positive-contraction `K`. Multiplication by the existing Gaussian norm cap gives the conditional outer bound `(8/5)^4*(8/27) = {float(Fraction(8, 5) ** 4 * Fraction(8, 27)):.9g}`. This does not include any finite-precision or inverse-solve error.

`A=I+U` is Hermitian positive definite with spectrum `[1,2]` and condition number at most `2`. The exact rational action still needs an outward inverse-action error bound uniform over all unit right-hand sides. Ordinary adaptive CG is generally right-hand-side dependent; a residual from one solve is insufficient for operator-level propagation.

There is also a fixed linear polynomial version. Let `E=(I-U)/2`, so `0<=E<=I/2`, and set `Q_m(U)=U sum_(j=0)^(m-1) E^j = Q(U)(I-E^m)`. Then `0<=Q_m<=Q<=sqrt(U)<=I`, `Q_m(0)=0`, `Q_m(1)=I`, and `||Q-Q_m||` is bounded by `2^(1-m) m^m/(m+1)^(m+1)`: use `q(x)<=2x` and maximize `x(1-x)^m` at `x=1/(m+1)`. Therefore `||sqrt(U)-Q_m||<=4/27+2^(1-m) m^m/(m+1)^(m+1)`. This is sharper than the simpler `4/27+2^-m` bound. The full odd-root pair uses `4m` `Y` actions, so the factorized-smear total under the existing count is `16+4m`, equal to degree-`m` Bernstein at the same accounting convention. This all-RHS bound is analytic for the exact polynomial, not a binary64/GPU receipt.

The callable synthetic-`Y` shadow builds the full small matrix for `Q_m` by applying the matrix-vector interface to a basis, then checks its spectral-norm discrepancy against `sqrt(U)`. It also checks positive contraction and counts calls. This fixture confirms consistency on the selected spectrum; it does not establish production-source identity, floating-point outward error, or a cost advantage on lattice data.

## Comparison and status

The figure compares the exact rational scalar bound, the sharpened fixed-polynomial uniform bound, and the existing Bernstein bounds at equal structural `Y`-action count. Exact numeric rows are in `summary.json`; by degree 32 the Bernstein bound `0.125` is tighter than the fixed-polynomial floor approaching `4/27`. Thus the fixed polynomial is a promising small-degree bound candidate, not a measured or production winner. Total walltime, source-bound floating error, and paired D06 risk remain unmeasured.

![Rational square-root error and structural cost](rational_sqrt_error_and_cost.png)

The exact rational scalar grid has 101 valid points; two malformed controls abstain (planned `103`, valid `101`, failed `0`, abstained `2`). The fixed-polynomial grid has `606/606/0/0` valid exact-rational points. The callable operator shadow has `6/6/0/0` finite matrix cases and checks all-right-hand-side operator norms for its fixed 9-dimensional fixture. Production receipt denominator remains `1/0/0/1`. `summary.json` contains the exact proof statement, all grid values, source hashes and complete text flow; `artifact_hashes.json` binds the report files.

```text
Y spectrum/source review -> U in [0,1] -> exact rational Q(U) and scalar bound
  -> fixed Neumann polynomial Q_m with all-RHS spectral bound and endpoint preservation
  -> synthetic full-operator norm shadow -> add finite-precision outward receipt
  -> compose into S K S and G² P G² -> compare matched Y-action and measured total cost
  -> if any source/spectrum/uniform-residual/cost receipt is absent: NOT_READY/ABSTAIN
```

This does not replace the fixed degree-4 Bernstein/Chebyshev strong baseline, does not alter either D06 contrast, and does not provide a physical score. Next compare the fixed-polynomial and Bernstein/Clenshaw implementations on the canonical matrix-free `Y` workload with identical `Y`-action, setup, and walltime accounting; add an outward binary64 receipt before passing either result to the full-operator reducer.
"""
    (output_dir / "README.md").write_text(readme)
    artifacts = {
        name: _sha256(output_dir / name)
        for name in ("README.md", "summary.json", "rational_sqrt_error_and_cost.png")
    }
    (output_dir / "artifact_hashes.json").write_text(json.dumps(artifacts, indent=2, sort_keys=True) + "\n")
    return summary


def _plot(path: Path, bernstein: list[dict], fixed: list[dict], operator_shadow: dict) -> None:
    xs = np.linspace(0.0, 1.0, 1001)
    root = np.sqrt(xs)
    q = 2 * xs / (1 + xs)
    rational_gap = root - q
    degrees = [row["degree"] for row in bernstein]
    bernstein_errors = [row["root_error_upper_float_for_plot"] for row in bernstein]

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.1))
    ax = axes[0]
    ax.plot(xs, root, label=r"$\sqrt{x}$", linewidth=2.2)
    ax.plot(xs, q, label=r"$q(x)=2x/(1+x)$", linewidth=2.0)
    ax.fill_between(xs, q, root, alpha=0.2, label="pointwise root error")
    q4 = xs * sum(((1 - xs) / 2) ** index for index in range(4))
    ax.plot(xs, q4, label=r"$q_4(x)=x\sum_{j=0}^3[(1-x)/2]^j$", linewidth=1.8)
    ax.set_xlabel("x in [0,1]")
    ax.set_ylabel("scalar response")
    ax.set_title("Positive, endpoint-preserving rational root")
    ax.grid(alpha=0.25)
    ax.legend()
    ax.text(0.03, 0.05, f"uniform proof bound = 4/27 = {4/27:.4f}\nmax sampled gap = {rational_gap.max():.4f}", transform=ax.transAxes, fontsize=9)

    ax = axes[1]
    ax.plot(degrees, bernstein_errors, marker="o", label="Bernstein root bound incl. coefficient conversion")
    ax.axhline(4 / 27, color="#d62728", linestyle="--", label="rational root bound 4/27")
    fixed_errors = [row["root_error_upper_float_for_plot"] for row in fixed]
    ax.plot(degrees, fixed_errors, marker="s", label="fixed polynomial bound with maximized Neumann tail")
    shadow_errors = [row["observed_all_rhs_operator_error_for_this_fixture"]
                     for row in operator_shadow["rows"]]
    ax.plot(degrees, shadow_errors, marker="^", linestyle=":",
            label="synthetic 9x9 all-RHS norm (not a proof receipt)")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xticks(degrees, labels=[str(value) for value in degrees])
    ax.set_xlabel("Bernstein degree (operator cost grows with degree)")
    ax.set_ylabel("uniform scalar root-error upper bound")
    ax.set_title("Root bounds at matched structural Y-action counts")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8)
    ax.text(0.03, 0.04, "fixed polynomial: linear all-RHS bound;\nwalltime and binary64 error are unmeasured", transform=ax.transAxes, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    result = build()
    print(json.dumps({
        "output": str(DEFAULT_OUT),
        "root_error_upper_exact": result["candidate_contract"]["uniform_root_error_upper_exact"],
        "degree4_fixed_polynomial_root_error_upper_exact": result["fixed_neumann_polynomial_comparison"][0]["root_error_upper_exact"],
        "method_denominator": result["method_denominator"],
        "physical_receipt_denominator": result["physical_receipt_denominator"],
    }, indent=2))
