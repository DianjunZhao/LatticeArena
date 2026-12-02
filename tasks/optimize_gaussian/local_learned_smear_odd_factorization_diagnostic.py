"""Compare D11 odd-root factorization with ten independent Clenshaw roots."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from .local_learned_smear import local_bernstein_smear
from .local_learned_smear_clenshaw import (
    apply_local_bernstein_smear_clenshaw,
    bernstein_sqrt_clenshaw_parameters,
)
from .local_learned_smear_odd_factorization import (
    apply_local_bernstein_smear_factorized_clenshaw,
    factorized_clenshaw_parameters,
)


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_odd_factorization_20261203_v1"
SOURCE_FILES = (
    "tasks/optimize_gaussian/local_learned_smear.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_factorization.py",
    "tasks/optimize_gaussian/local_learned_smear_odd_factorization_diagnostic.py",
    "tests/test_optimize_local_learned_smear_odd_factorization.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _fixture(seed: int = 20261203) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    raw = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    vectors, _ = np.linalg.qr(raw)
    eigenvalues = np.linspace(0.03, 0.97, 8)
    y = (vectors * eigenvalues) @ vectors.conj().T
    controls = rng.uniform(0.05, 0.95, size=(5, 4, 1, 1))
    controls[4] = 1.0
    return y, controls


def _matrix_from_action(action, dimension: int) -> tuple[np.ndarray, int]:
    calls = 0

    def counted_apply_y(vector):
        nonlocal calls
        calls += 1
        return action[0] @ vector

    identity = np.eye(dimension, dtype=np.complex128)
    matrix = np.column_stack([
        action[1](counted_apply_y, identity[:, i]) for i in range(dimension)
    ])
    return matrix, calls // dimension


def build(output_dir: Path = DEFAULT_OUT, *, degrees: tuple[int, ...] = (8, 16, 32, 64),
          seed: int = 20261203) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite D11 factorization report: {output_dir}")
    if not degrees or any(isinstance(value, bool) or not isinstance(value, int)
                          or value < 1 for value in degrees):
        raise ValueError("degrees must be a nonempty sequence of positive integers")
    if len(set(degrees)) != len(degrees):
        raise ValueError("degrees must be unique")

    y, controls = _fixture(seed)
    target = local_bernstein_smear(y, controls, ncolor=2)
    baseline_matrix = None
    rows = []
    for degree in degrees:
        factorized_matrix, factorized_calls = _matrix_from_action(
            (y, lambda apply_y, vector: apply_local_bernstein_smear_factorized_clenshaw(
                apply_y, vector, controls, degree=degree, ncolor=2,
            )),
            y.shape[0],
        )
        baseline_matrix, baseline_calls = _matrix_from_action(
            (y, lambda apply_y, vector: apply_local_bernstein_smear_clenshaw(
                apply_y, vector, controls, degree=degree, ncolor=2,
            )),
            y.shape[0],
        )
        factorized_parameters = factorized_clenshaw_parameters(degree)
        baseline_parameters = bernstein_sqrt_clenshaw_parameters(degree)
        factorized_error = float(np.linalg.norm(factorized_matrix - target, ord=2))
        baseline_error = float(np.linalg.norm(baseline_matrix - target, ord=2))
        eigenvalues = np.linalg.eigvalsh(
            0.5 * (factorized_matrix + factorized_matrix.conj().T)
        )
        rows.append({
            "degree": degree,
            "baseline_operator_error": baseline_error,
            "factorized_operator_error": factorized_error,
            "baseline_error_upper_before_runtime_rounding": float(
                baseline_parameters["smear_operator_error_upper_exact_polynomial"]
            ),
            "factorized_error_upper_before_runtime_rounding": float(
                factorized_parameters[
                    "coefficient_converted_polynomial_smear_error_upper"
                ]
            ),
            "baseline_y_applications_per_smear_vector": baseline_calls,
            "factorized_y_applications_per_smear_vector": factorized_calls,
            "expected_baseline_y_applications": 40 * degree,
            "expected_factorized_y_applications": 4 * degree + 16,
            "factorized_min_eigenvalue": float(eigenvalues[0]),
            "factorized_max_eigenvalue": float(eigenvalues[-1]),
            "matrix_dimension": int(y.shape[0]),
        })

    if rows[-1]["factorized_y_applications_per_smear_vector"] != 4 * rows[-1]["degree"] + 16:
        raise AssertionError("factorized application count differs from the derivation")
    if rows[-1]["baseline_y_applications_per_smear_vector"] != 40 * rows[-1]["degree"]:
        raise AssertionError("baseline application count differs from the existing implementation")

    output_dir.mkdir(parents=True, exist_ok=False)
    _plot(output_dir / "factorized_error_cost.png", rows)
    summary = {
        "classification": "SYNTHETIC_D11_OPERATOR_MECHANISM_DIAGNOSTIC",
        "physical_score": None,
        "seed": seed,
        "matrix_dimension": int(y.shape[0]),
        "control_shape": list(controls.shape),
        "operator": "Hermitian contraction Y with site-local diagonal D_i in [0,1], D4=I",
        "degrees": rows,
        "theory": {
            "U": "4Y(I-Y)",
            "odd_factorization": "R1 D1 R1 + R3 D3 R3 = sqrt(U) K sqrt(U)",
            "K": "(I-Y)D1(I-Y)+Y D3 Y",
            "K_norm_upper": 1.0,
            "exact_rational_polynomial_error": "2 epsilon for the shared sqrt(U) approximation",
            "coefficient_converted_polynomial_error": "2 epsilon + epsilon^2 before recurrence/Y runtime rounding",
            "y_call_count": "4d+16 per smear vector; add 4 for the G^2 outer sandwich",
            "baseline_y_call_count": "40d per smear vector; add 4 for the G^2 outer sandwich",
        },
        "denominators": {
            "synthetic_degrees": {"planned": len(rows), "valid": len(rows),
                                  "failed": 0, "abstained": 0},
            "physical_d11_runs": {"planned": 1, "valid": 0, "failed": 0,
                                  "abstained": 1},
        },
        "limitations": [
            "the dense 8x8 fixture is synthetic and does not establish GPU wall time",
            "binary64 Clenshaw and apply_y rounding have no outward residual receipt",
            "the exact-arithmetic positivity/contraction proof is not a runtime certification",
            "no D04 objective, SLSQP comparison, paired block risk or held-out physics score was evaluated",
        ],
        "source_hashes": {name: _sha256(ROOT / name) for name in SOURCE_FILES},
        "text_flow": [
            "degree-four Bernstein root factors R1 and R3 share U=4Y(I-Y)",
            "combine odd sandwiches into sqrt(U) K sqrt(U)",
            "evaluate two shared p_d(U) actions plus four Y-actions for K",
            "keep R0, R2, R4 as explicit low-degree polynomial actions",
            "compare operator error, Y-call count, and synthetic spectrum",
            "production outward residuals and D04 paired risk remain separate gates",
        ],
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    last = rows[-1]
    readme = f"""# D11 shared odd-root factorization

The four-degree Bernstein root factors obey

`R0=(I-Y)^2`, `R1=(I-Y)sqrt(U)`, `R2=sqrt(6)Y(I-Y)`,
`R3=Y sqrt(U)`, `R4=Y^2`, `U=4Y(I-Y)`.

Because `Y` commutes with `sqrt(U)` but the local diagonal controls need not
commute with `Y`, combine the two odd terms without moving a control through a
matrix function:

`R1 D1 R1 + R3 D3 R3 = sqrt(U) K sqrt(U)`,
`K=(I-Y)D1(I-Y)+Y D3Y`.

For `0<=Y<=I` and `0<=D1,D3<=I`, `0<=K<=(I-Y)^2+Y^2<=I`. Replacing both
shared square roots by the same exact Bernstein lower polynomial `p_d(U)` has
operator error at most `2 epsilon`, where
`epsilon=||p_d-sqrt||_infinity`. Since `p_d(U)^2<=U`, the odd contribution
remains positive and no larger than the exact odd Bernstein contribution.
These are exact-arithmetic statements. The current helper converts the
Chebyshev coefficients and recurrence to binary64; no runtime residual receipt
is included.

The structural count falls from `40d` Y applications per smear vector to
`4d+16` (`+4` for the existing Gaussian `G^2` outer sandwich). At `d={last['degree']}`
the fixture used `{last['baseline_y_applications_per_smear_vector']}` vs
`{last['factorized_y_applications_per_smear_vector']}` calls, with measured
operator errors `{last['baseline_operator_error']:.6g}` vs
`{last['factorized_operator_error']:.6g}`. This 8x8 dense CPU fixture reports
call counts, not wall-clock performance.

![D11 factorized operator error and Y-call counts](factorized_error_cost.png)

Text flow: `R1/R3 share U -> exact odd factorization -> two p_d(U) applications
+ K -> compare against dense root target and existing Clenshaw -> runtime
residual, canonical stencil, GPU cost, D04 objective and paired risk remain
open`. This does not answer whether learned smearing beats same-budget SLSQP or
the fixed degree-4 Chebyshev baseline. Keep all three Optimize arms.
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_hashes = {
        name: _sha256(output_dir / name)
        for name in ("README.md", "summary.json", "factorized_error_cost.png")
    }
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps(artifact_hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


def _plot(path: Path, rows: list[dict]) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch

    degrees = np.asarray([row["degree"] for row in rows])
    fig, axes = plt.subplots(1, 3, figsize=(15.3, 4.8),
                             gridspec_kw={"width_ratios": [1.0, 1.0, 1.2]})
    axes[0].loglog(degrees, [row["baseline_operator_error"] for row in rows],
                   "o-", label="five independent Bernstein roots", color="#bd5b4e")
    axes[0].loglog(degrees, [row["factorized_operator_error"] for row in rows],
                   "o-", label="shared odd root", color="#287b88")
    axes[0].set_xlabel("Bernstein approximation degree d")
    axes[0].set_ylabel(r"$||P_d-P||_2$ on synthetic $Y$")
    axes[0].set_title("Dense 8x8 mechanism error")
    axes[0].grid(True, which="both", alpha=0.2)
    axes[0].legend(fontsize=7)

    axes[1].plot(degrees, [row["baseline_y_applications_per_smear_vector"] for row in rows],
                 "o-", label="existing Clenshaw: 40d", color="#bd5b4e")
    axes[1].plot(degrees, [row["factorized_y_applications_per_smear_vector"] for row in rows],
                 "o-", label="factorized: 4d+16", color="#287b88")
    axes[1].set_xlabel("degree d")
    axes[1].set_ylabel("Y operator applications / vector")
    axes[1].set_title("Structural work count (not timing)")
    axes[1].grid(alpha=0.2)
    axes[1].legend(fontsize=7)

    axes[2].set_xlim(0, 1)
    axes[2].set_ylim(0, 1)
    axes[2].axis("off")
    axes[2].set_title("Operator data flow")
    flow = [
        (0.08, 0.76, 0.84, 0.13, "R1/R3 share U = 4Y(I-Y)"),
        (0.08, 0.52, 0.84, 0.13, "K = (I-Y)D1(I-Y) + YD3Y"),
        (0.08, 0.28, 0.84, 0.13, "p_d(U) K p_d(U); exact error <= 2 epsilon"),
    ]
    for i, (x, y, width, height, label) in enumerate(flow):
        axes[2].add_patch(FancyBboxPatch(
            (x, y), width, height, boxstyle="round,pad=0.015",
            facecolor="#edf4f6", edgecolor="#526777",
        ))
        axes[2].text(x + width / 2, y + height / 2, label,
                     ha="center", va="center", fontsize=8)
        if i < len(flow) - 1:
            axes[2].annotate("", xy=(0.5, y - 0.07), xytext=(0.5, y),
                             arrowprops={"arrowstyle": "->", "lw": 1.2})
    axes[2].text(0.5, 0.08, "runtime residual + GPU cost still unmeasured",
                 ha="center", color="#9b302b", fontsize=8)
    fig.suptitle("Optimize D11: factor the shared odd Bernstein root", fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
