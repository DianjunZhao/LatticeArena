"""Plot a conditional finite-precision support sensitivity for Wilson C.

No gauge configurations or loop measurements are read.  The inputs below are
declared scenarios, not estimates of production roundoff.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from tasks.wilson_loop.c_lane_finite_precision_support import (
    CORNER_LENGTHS,
    rectangle_path_error_bound,
)


DEFAULT_OUT = ROOT / "tasks/wilson_loop/c_lane_finite_precision_support_20261201_v1"
EPSILON_GRID = (0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-3, 1e-2)
THETA_GRID = (0.0, 1e-12, 1e-9, 1e-6, 1e-3, 1e-2, math.pi)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def build_rows() -> list[dict[str, float | int | str]]:
    rows: list[dict[str, float | int | str]] = []
    for epsilon in EPSILON_GRID:
        for theta in THETA_GRID:
            for corner, length in CORNER_LENGTHS.items():
                bound = rectangle_path_error_bound(
                    gram_defect=epsilon,
                    determinant_phase=theta,
                    factor_count=length,
                )
                support = bound["computed_trace_support"]
                rows.append({
                    "corner": corner,
                    "factor_count": length,
                    "gram_defect_upper": epsilon,
                    "determinant_phase_upper_radian": theta,
                    "factor_distance_upper": bound["factor_distance_upper"],
                    "factor_only_loop_error_upper": bound["factor_only_error_upper"],
                    "support_lower": support[0],
                    "support_upper": support[1],
                    "support_width": support[1] - support[0],
                    "is_declared_sensitivity_only": 1,
                })
    return rows


def _write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _make_plot(path: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.4, 5.2), constrained_layout=True)
    colors = {"W25": "#4C78A8", "W26": "#F58518",
              "W35": "#54A24B", "W36": "#E45756"}
    epsilon_values = np.logspace(-16, -2, 80)
    for corner, length in CORNER_LENGTHS.items():
        eta = [rectangle_path_error_bound(
            gram_defect=float(epsilon), determinant_phase=0.0,
            factor_count=length,
        )["factor_only_error_upper"] for epsilon in epsilon_values]
        axes[0].loglog(epsilon_values, eta, label=f"{corner} (ℓ={length})",
                       color=colors[corner], linewidth=2)
    axes[0].set_xlabel(r"Uniform Gram-defect bound $\epsilon$")
    axes[0].set_ylabel(r"Path deviation $\eta_\ell$ (phase bound $\theta=0$)")
    axes[0].set_title("Accumulation over rectangle factors")
    axes[0].grid(True, which="both", alpha=0.25)
    axes[0].legend(frameon=False)

    theta_values = np.logspace(-16, -2, 80)
    for corner, length in CORNER_LENGTHS.items():
        eta = [rectangle_path_error_bound(
            gram_defect=1e-6, determinant_phase=float(theta),
            factor_count=length,
        )["factor_only_error_upper"] for theta in theta_values]
        axes[1].loglog(theta_values, eta,
                       label=f"{corner} (ℓ={length})",
                       color=colors[corner], linewidth=2)
    axes[1].scatter([math.pi], [2.0**18 - 1.0], marker="x", color="#111111",
                    zorder=5, label=r"$\epsilon=0,\theta=\pi$ (W36)")
    axes[1].annotate("phase-only negative control\nlarge bound",
                     xy=(math.pi, 2.0**18 - 1.0), xytext=(2e-4, 2e2),
                     arrowprops={"arrowstyle": "->", "color": "#333333"},
                     fontsize=8)
    axes[1].set_xlabel(r"Uniform determinant-phase bound $\theta$ (radians)")
    axes[1].set_ylabel(r"Path deviation $\eta_\ell$ ($\epsilon=10^{-6}$)")
    axes[1].set_title("Determinant phase must be controlled")
    axes[1].grid(True, which="both", alpha=0.25)
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("Wilson C: conditional finite-precision support screen")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def _fmt(value: float) -> str:
    return f"{value:.9g}"


def _render_readme(out: Path, source_hash: str,
                   csv_hash: str, plot_hash: str) -> str:
    examples = []
    scenarios = ((0.0, 0.0), (1e-12, 0.0), (1e-6, 1e-6),
                 (1e-3, 1e-3), (0.0, math.pi))
    for epsilon, theta in scenarios:
        b = rectangle_path_error_bound(
            gram_defect=epsilon, determinant_phase=theta,
            factor_count=CORNER_LENGTHS["W36"],
        )
        examples.append(
            f"| `{_fmt(epsilon)}` | `{_fmt(theta)}` | "
            f"`{_fmt(b['factor_distance_upper'])}` | "
            f"`{_fmt(b['factor_only_error_upper'])}` | "
            f"`[{_fmt(b['computed_trace_support'][0])}, "
            f"{_fmt(b['computed_trace_support'][1])}]` |"
        )
    return f"""# Wilson C finite-precision support screen

![Conditional path-error sensitivity](c_lane_finite_precision_support.png)

## Purpose and evidence class

This is a conditional formula/CPU sensitivity screen. It reads no gauge files,
loop measurements, production manifests, or sealed inputs. The grid values are
assumed bounds, not measured residuals. The report demonstrates how a valid
uniform bound would propagate; it does not provide such a production bound.

For a nonsingular factor `M`, let `P` be its right polar unitary factor. If
`||M†M-I||₂ ≤ ε < 1`, and the principal phase satisfies
`|arg det(M)| ≤ θ ≤ π`, then

```text
Q = exp(-i arg(det M)/3) P ∈ SU(3)
d = ε/(1 + sqrt(1-ε)) + 2 sin(θ/6)
||M-Q||₂ ≤ d.
```

The first term bounds the singular-value displacement from the polar unitary;
the second corrects its determinant phase. The same bound holds for `M†`.
For a path with factor bounds `d_i`, sequential replacement gives

```text
|| product(M_i) - product(Q_i) ||₂
    ≤ product(1+d_i) - 1.
```

The selected Creutz corners have `(R,T)` path lengths
`W25:14, W26:16, W35:16, W36:18`. For each corner, the normalized real trace
of the comparison SU(3) product has sharp support `[-1/2, 1]`; therefore the
computed exact-arithmetic product has conditional support
`[-1/2-η, 1+η]`. Add a separately outward-bounded product/trace/normalization
arithmetic error to `η`. This is not a source-derived interval.

## Scenario values

The table shows the longest selected rectangle `W36` (18 factors). The
`θ=π` row is a phase-only negative control: a Gram-defect bound alone cannot
enforce SU(3) support. In particular, a unitary matrix can have zero Gram
defect while its determinant phase is nonzero.

| Assumed `ε` | Assumed `θ` (rad) | Per-factor `d` | `η` for W36 | Conditional support |
|---:|---:|---:|---:|---:|
{chr(10).join(examples)}

The full grid contains {len(build_rows())} scenario/corner rows with
`planned/valid/failed/abstained = {len(build_rows())}/{len(build_rows())}/0/0`.
""" + f"""
## How this could attach to the C lane

```text
uniform per-factor Gram + determinant-phase receipts
  -> polar-to-SU(3) path bound for each of four rectangles
  -> add product/trace arithmetic bound
  -> either widen computed-loop support for an optional Markov route,
     or expand an already-covered computed-mean box by ±η for the canonical loop
  -> require every expanded lower mean > 0
  -> propagate the signed four-log Creutz ratio and check the frozen 0.02 target
```

Expanding a covered mean box by a deterministic `±η` preserves the same
coverage event and requires no new alpha or TV payment. The frozen paired MBB
remains the selected C route and still needs its independent coverage receipt.
Do not intersect or choose the narrower of independently generated intervals
without a prespecified joint coverage ledger.

The polar comparison is to the constructed `Q_i`, not automatically to the
canonical spatial-stout output. A wrong but exactly unitary kernel can have
`η=0` under this comparison and still compute the wrong observable. To target
the canonical estimator, bind a pointwise error certificate to the exact
source bytes and reviewed stout implementation, or prove a composed error from
the canonical factor to `Q_i`. Uniform bounds must cover the full production
measurement rule, including temporal and post-stout factors; the maximum seen
in a few public configurations is not a uniform bound.

## Denominators and hashes

- External measurements read: `0`.
- Physical link/loop receipts: `planned/valid/failed/abstained = 1/0/0/1`.
- Formula scenarios: `planned/valid/failed/abstained = {len(build_rows())}/{len(build_rows())}/0/0`.
- Independent coverage or physical truth supplied: no.
- Source script SHA-256: `{source_hash}`.
- Scenario CSV SHA-256: `{csv_hash}`.
- Figure SHA-256: `{plot_hash}`.

This screen does not change Wilson C's frozen finite-`T` Creutz estimand,
MBB/precision rule, F ground-state-force lane, `NOT_READY/UNCERTIFIED`,
`physical_score=null`, or sealed-data boundary.
"""


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite existing output: {output_dir}")
    output_dir.mkdir(parents=True)
    csv_path = output_dir / "finite_precision_support_scenarios.csv"
    plot_path = output_dir / "c_lane_finite_precision_support.png"
    readme_path = output_dir / "README.md"
    rows = build_rows()
    _write_csv(csv_path, rows)
    _make_plot(plot_path)
    source_path = Path(__file__).resolve()
    source_hash, csv_hash, plot_hash = map(sha256, (source_path, csv_path, plot_path))
    readme_path.write_text(
        _render_readme(output_dir, source_hash, csv_hash, plot_hash), encoding="utf-8",
    )
    manifest = {
        "schema": "wilson-c-finite-precision-support-screen-v1",
        "evidence_class": "conditional_formula_sensitivity_only",
        "external_inputs_read": [],
        "physical_evidence_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
        },
        "scenario_denominator": {
            "planned": len(rows), "valid": len(rows), "failed": 0, "abstained": 0,
        },
        "source_sha256": source_hash,
        "artifacts_sha256": {
            csv_path.name: csv_hash,
            plot_path.name: plot_hash,
            readme_path.name: sha256(readme_path),
        },
        "physical_score": None,
        "certified": False,
    }
    (output_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    result = build(args.output_dir)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
