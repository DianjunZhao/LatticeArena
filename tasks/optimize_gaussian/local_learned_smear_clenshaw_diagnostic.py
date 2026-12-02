"""Compare O(d) Clenshaw and O(d^2) de Casteljau actions on one CPU toy."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
from time import perf_counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tasks.optimize_gaussian.local_learned_smear import (
    local_bernstein_smear,
    local_control_fields,
)
from tasks.optimize_gaussian.local_learned_smear_diagnostic import (
    COEFFICIENTS,
    _dense_y,
    _toy_links,
)
from tasks.optimize_gaussian.local_learned_smear_matrix_free import (
    apply_local_bernstein_smear,
    bernstein_sqrt_parameters,
)
from tasks.optimize_gaussian.local_learned_smear_clenshaw import (
    apply_local_bernstein_smear_clenshaw,
    bernstein_sqrt_chebyshev_coefficients,
    bernstein_sqrt_clenshaw_parameters,
)


DEFAULT_OUT = ROOT / "tasks/optimize_gaussian/local_learned_smear_clenshaw_cpu_20261203_v1"
DEGREES = (1, 2, 4, 8, 16, 32, 64)
SOURCE_PATHS = (
    "tasks/optimize_gaussian/local_learned_smear_clenshaw.py",
    "tasks/optimize_gaussian/local_learned_smear_clenshaw_diagnostic.py",
    "tasks/optimize_gaussian/local_learned_smear_matrix_free.py",
    "tasks/optimize_gaussian/local_learned_smear.py",
    "tasks/optimize_gaussian/local_learned_smear_diagnostic.py",
    "tasks/optimize_gaussian/features.py",
    "tasks/optimize_gaussian/kernels.py",
    "tests/test_optimize_local_learned_smear_clenshaw.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _counted_y(matrix: np.ndarray, counter: list[int]):
    def apply(value: np.ndarray) -> np.ndarray:
        counter[0] += 1
        return matrix @ value
    return apply


def run(out_dir: Path = DEFAULT_OUT) -> dict:
    if out_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic directory: {out_dir}")
    links = _toy_links()
    y = _dense_y(links)
    controls = local_control_fields(links, COEFFICIENTS)
    exact = local_bernstein_smear(y, controls)
    identity = np.eye(y.shape[0], dtype=np.complex128)
    rows = []

    for degree in DEGREES:
        dc_parameters = bernstein_sqrt_parameters(degree)
        clenshaw_parameters = bernstein_sqrt_clenshaw_parameters(degree)

        dc_calls = [0]
        dc_start = perf_counter()
        dc = apply_local_bernstein_smear(
            _counted_y(y, dc_calls), identity, controls, degree=degree,
        )
        dc_seconds = perf_counter() - dc_start
        dc = 0.5 * (dc + dc.conj().T)

        clenshaw_calls = [0]
        clenshaw_start = perf_counter()
        clenshaw = apply_local_bernstein_smear_clenshaw(
            _counted_y(y, clenshaw_calls), identity, controls, degree=degree,
        )
        clenshaw_seconds = perf_counter() - clenshaw_start
        clenshaw = 0.5 * (clenshaw + clenshaw.conj().T)
        eigenvalues = np.linalg.eigvalsh(clenshaw)

        row = {
            "degree": degree,
            "root_sup_error_upper_exact_polynomial": clenshaw_parameters[
                "sqrt_sup_error_upper_exact_polynomial"
            ],
            "smear_error_upper_exact_polynomial": clenshaw_parameters[
                "smear_operator_error_upper_exact_polynomial"
            ],
            "smear_error_clenshaw_vs_dense_sqrt": float(
                np.linalg.norm(clenshaw - exact, ord=2)
            ),
            "smear_error_de_casteljau_vs_dense_sqrt": float(
                np.linalg.norm(dc - exact, ord=2)
            ),
            "clenshaw_vs_de_casteljau_error": float(
                np.linalg.norm(clenshaw - dc, ord=2)
            ),
            "clenshaw_eigenvalue_range_observed": [
                float(eigenvalues[0]), float(eigenvalues[-1]),
            ],
            "chebyshev_coefficient_l1": clenshaw_parameters[
                "chebyshev_coefficient_l1"
            ],
            "coefficient_rounding_l1_upper": clenshaw_parameters[
                "chebyshev_coefficient_rounding_l1_upper"
            ],
            "y_operator_applications_clenshaw": clenshaw_calls[0],
            "y_operator_applications_de_casteljau": dc_calls[0],
            "y_operator_applications_clenshaw_expected": clenshaw_parameters[
                "y_operator_applications_per_smear_vector"
            ],
            "y_operator_applications_de_casteljau_expected": dc_parameters[
                "y_matvecs_per_smear_vector"
            ],
            "action_count_ratio_de_casteljau_over_clenshaw": (
                dc_calls[0] / clenshaw_calls[0]
            ),
            "dense_multi_rhs_clenshaw_seconds": clenshaw_seconds,
            "dense_multi_rhs_de_casteljau_seconds": dc_seconds,
            "runtime_rounding_certified": False,
        }
        rows.append(row)

    out_dir.mkdir(parents=True, exist_ok=False)
    with (out_dir / "degree_summary.csv").open("w", encoding="utf-8") as stream:
        fields = list(rows[0])
        stream.write(",".join(fields) + "\n")
        for row in rows:
            stream.write(",".join(str(row[name]) for name in fields) + "\n")

    degrees = np.asarray(DEGREES)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    axes[0].loglog(
        degrees, [row["smear_error_clenshaw_vs_dense_sqrt"] for row in rows],
        "o-", label="Clenshaw vs dense sqrt target",
    )
    axes[0].loglog(
        degrees, [min(1.0, row["smear_error_upper_exact_polynomial"]) for row in rows],
        "s--", label="exact polynomial bound (no runtime roundoff)",
    )
    axes[0].set_xticks(degrees, [str(item) for item in degrees])
    axes[0].set_xlabel("Bernstein degree d")
    axes[0].set_ylabel("operator error")
    axes[0].set_title("Same synthetic 2³ SU(3) links")
    axes[0].legend(fontsize=8)

    axes[1].loglog(
        degrees, [row["y_operator_applications_clenshaw"] for row in rows],
        "o-", label="Chebyshev Clenshaw O(d)",
    )
    axes[1].loglog(
        degrees, [row["y_operator_applications_de_casteljau"] for row in rows],
        "s--", label="Bernstein de Casteljau O(d²)",
    )
    axes[1].set_xticks(degrees, [str(item) for item in degrees])
    axes[1].set_xlabel("degree d for each sqrt(Bᵢ)")
    axes[1].set_ylabel("Y operator applications per P vector")
    axes[1].set_title("Action count; dense CPU time is illustrative only")
    axes[1].legend(fontsize=8)
    fig.suptitle("D11 Bernstein square-root evaluator: Clenshaw mechanism diagnostic")
    fig.savefig(out_dir / "clenshaw_error_cost.png", dpi=160)
    plt.close(fig)

    summary = {
        "schema": "optimize-local-learned-smear-clenshaw-diagnostic-v1",
        "classification": "SYNTHETIC_CPU_EVALUATOR_MECHANISM_ONLY",
        "grid": [2, 2, 2],
        "gauge_group": "synthetic SU(3) links",
        "degrees": rows,
        "polynomial": (
            "Bernstein lower controls floor(1e24*sqrt(k/d))/1e24; exact rational "
            "power-to-Chebyshev conversion; binary64 Clenshaw recurrence"
        ),
        "cost_model": (
            "d B_i actions per square-root vector; four Y actions per B_i; "
            "ten square-root actions per P vector; O(d) Y applications"
        ),
        "denominator": {"planned": len(rows), "valid": len(rows), "failed": 0, "abstained": 0},
        "physical_evidence_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
        },
        "physical_score": None,
        "certified": False,
        "limitations": [
            "the links and site controls are synthetic, with no learned fit or held-out objective",
            "the exact rational Bernstein polynomial preserves the under-approximation contract",
            "binary64 Clenshaw coefficient conversion is bounded, but recurrence and Y-action rounding are not enclosed",
            "observed positivity/contraction on one toy does not prove runtime positivity for all inputs",
            "dense multi-RHS CPU timings are not production GPU/stencil benchmarks",
            "no same-budget SLSQP comparison or D06 risk/cost receipt was produced",
        ],
        "text_flow": (
            "same synthetic SU(3) links and controls -> exact rational Bernstein polynomial -> "
            "Clenshaw matrix-free action -> compare dense sqrt and de Casteljau -> "
            "report approximation error, spectrum, coefficient conditioning, and Y-call count"
        ),
        "source_paths": list(SOURCE_PATHS),
    }
    (out_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    protocol = {
        "schema": "optimize-local-learned-smear-clenshaw-protocol-v1",
        "degrees": list(DEGREES),
        "grid": [2, 2, 2],
        "controls": "fixed sigmoid fields from the existing synthetic diagnostic",
        "independent_physical_confirmation": False,
        "runtime_rounding_receipt": False,
        "source_paths": list(SOURCE_PATHS),
    }
    (out_dir / "protocol.json").write_text(
        json.dumps(protocol, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    source_hashes = {path: _sha256(ROOT / path) for path in SOURCE_PATHS}
    (out_dir / "source_hashes.json").write_text(
        json.dumps(source_hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = """# D11 Chebyshev-Clenshaw evaluator diagnostic

**Synthetic CPU mechanism evidence only. No production links, sealed inputs, GPU/QUDA, learned fit, or held-out physical objective were used. `physical_score=null`; D11 remains uncertified.**

The degree-`d` Bernstein polynomial uses rational downward-rounded controls
`floor(10^24 sqrt(k/d))/10^24`. Exact `Fraction` arithmetic converts that same
polynomial to the Chebyshev basis `sum c_k T_k(2x-1)`. Its exact polynomial still
satisfies `0 <= p(x) <= sqrt(x)` and preserves both endpoints. Chebyshev
Clenshaw evaluates one `p(B_i(Y)) v` in `d` applications of `B_i`; each block
application uses four `Y` actions. The ten root actions in one `P` vector
therefore cost `40 d` `Y` applications, compared with `20 d(d+1)` for de
Casteljau.

The figure and table compare both methods on the same deterministic synthetic
`2^3` SU(3) link fixture. The left panel reports measured operator error against
the dense exact-square-root target and the exact-polynomial bound; the right
panel shows the linear versus quadratic action count. At degree 64, Clenshaw
uses 2,560 versus 83,200 `Y` applications (32.5x fewer). The Chebyshev
coefficient L1 norm is recorded as a conditioning diagnostic.

![Clenshaw error and action-count diagnostic](clenshaw_error_cost.png)

This establishes an O(d) CPU evaluator candidate and an independent comparison
against the dense square-root target, not a production arithmetic certificate.
The exact rational polynomial has the Bernstein under-approximation proof, but the binary64
coefficient conversion and Clenshaw/Y recurrence have no outward runtime
enclosure; observed positivity and contraction on this toy do not prove them
for every input. The dense CPU timing is not a GPU/stencil benchmark. Full
planned/valid/failed/abstained denominator is recorded in `summary.json`;
production physical-evidence denominator remains `1/0/0/1`.

Text flow: `same synthetic links -> exact rational Bernstein controls -> exact
power/Chebyshev transform -> O(d) Clenshaw operator action -> compare dense
sqrt and de Casteljau outputs -> plot error and action count -> retain runtime
rounding, held-out learning, same-budget SLSQP/Chebyshev comparison, and
production authorization gates`.
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    artifact_names = (
        "README.md", "clenshaw_error_cost.png", "degree_summary.csv",
        "protocol.json", "summary.json", "source_hashes.json",
    )
    artifact_hashes = {name: _sha256(out_dir / name) for name in artifact_names}
    (out_dir / "artifact_hashes.json").write_text(
        json.dumps({"artifacts": artifact_hashes}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(json.dumps(run(args.output), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
