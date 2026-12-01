"""Compare two-sided and one-sided Markov radii for the Pion IUT LCB.

This is a conditional CPU screen. It reads no physical or sealed data and
does not alter the selected bounded block-risk estimand or production gate.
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

from tasks.pion_projection.bounded_block_risk_markov_varying import (
    time_varying_markov_radius_from_gap_bound,
)


DEFAULT_OUT = ROOT / "tasks/pion_projection/bounded_block_risk_iut_one_sided_20261201_v1"
N_BLOCKS = 4000
GAMMA = 0.20
ALPHA_SCORE = 0.04
ALPHA_ANCHOR = 0.01
TV = 0.001
THRESHOLD = 0.05
TARGET_M = 1.55
DOMAIN = (0.1, 3.0)
FAILED_STRESS = 0.01
ANCHOR_SHIFT_STRESS = 0.002
INITIAL_POSITIVE_PROBABILITIES = (0.599, 0.600, 0.601)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def design() -> dict[str, float]:
    t = (TARGET_M - DOMAIN[0]) / (DOMAIN[1] - DOMAIN[0])
    m = max(t * t, (1.0 - t) ** 2)
    lam = (1.0 + m) / 2.0
    return {"target": TARGET_M, "t": t, "M": m, "lambda": lam}


def radius(blocks: int, tail: str) -> float:
    return float(time_varying_markov_radius_from_gap_bound(
        blocks=blocks,
        gamma_ps_lower=GAMMA,
        family=1,
        alpha_stationary=ALPHA_SCORE - TV,
        deviation_tail=tail,
    )["radius"])


def lcb_ceiling(blocks: int, tail: str, *, failed_fraction: float = 0.0,
                anchor_shift: float = 0.0) -> float:
    d = design()
    sample_mean_ceiling = (1.0 - failed_fraction) * d["M"] - failed_fraction
    return sample_mean_ceiling - d["lambda"] * (radius(blocks, tail) + 2.0 * TV) - anchor_shift


def first_feasible_blocks(tail: str, *, failed_fraction: float = 0.0,
                          anchor_shift: float = 0.0) -> int:
    lower, upper = 1, 1
    while lcb_ceiling(upper, tail, failed_fraction=failed_fraction,
                      anchor_shift=anchor_shift) <= THRESHOLD:
        upper *= 2
        if upper > 10_000_000:
            raise ValueError("no feasible block count in planning range")
    while lower < upper:
        middle = (lower + upper) // 2
        if lcb_ceiling(middle, tail, failed_fraction=failed_fraction,
                       anchor_shift=anchor_shift) > THRESHOLD:
            upper = middle
        else:
            lower = middle + 1
    return lower


def _write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _count_threshold(tail: str, *, n: int = N_BLOCKS) -> int:
    d = design()
    raw_cut = THRESHOLD + d["lambda"] * (radius(n, tail) + 2.0 * TV)
    # score mean = 0.5 * positive_fraction - 0.25 for scores +/- 0.25.
    return math.floor(n * 2.0 * (raw_cut + 0.25)) + 1


def exact_markov_positive_count_tail(*, initial_positive: float,
                                     minimum_positive_count: int,
                                     n: int = N_BLOCKS) -> dict[str, float | int]:
    """Dynamic-program the stationary two-state chain's count tail in longdouble."""
    p01 = np.longdouble(3.0 / 25.0)
    p11 = np.longdouble(23.0 / 25.0)
    p00, p10 = 1.0 - p01, 1.0 - p11
    p_plus = np.longdouble(initial_positive)
    if not 0.0 <= p_plus <= 1.0 or not 1 <= minimum_positive_count <= n + 1:
        raise ValueError("invalid initial law or count threshold")
    state0 = np.zeros(n + 1, dtype=np.longdouble)
    state1 = np.zeros(n + 1, dtype=np.longdouble)
    state0[0] = 1.0 - p_plus
    state1[1] = p_plus
    for _ in range(1, n):
        next0 = state0 * p00 + state1 * p10
        next1 = np.zeros_like(state1)
        next1[1:] = state0[:-1] * p01 + state1[:-1] * p11
        state0, state1 = next0, next1
    total_mass = np.sum(state0 + state1, dtype=np.longdouble)
    if minimum_positive_count > n:
        probability = np.longdouble(0.0)
    else:
        probability = np.sum(
            state0[minimum_positive_count:] + state1[minimum_positive_count:],
            dtype=np.longdouble,
        )
    return {
        "planned_blocks": n,
        "initial_positive_probability": float(p_plus),
        "minimum_positive_count": minimum_positive_count,
        "tail_probability": float(probability),
        "total_probability_mass": float(total_mass),
    }


def _make_plot(path: Path, curve_rows: list[dict], dp_rows: list[dict]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), constrained_layout=True)
    for tail, label, color in (
        ("two_sided", "Historical two-sided radius", "#4C78A8"),
        ("upper", "Opt-in upper-tail radius", "#E45756"),
    ):
        selected = [row for row in curve_rows if row["tail"] == tail]
        axes[0].plot([row["blocks"] for row in selected],
                     [row["best_case_lcb"] for row in selected],
                     color=color, linewidth=2, label=label)
    axes[0].axhline(THRESHOLD, color="#333333", linestyle="--", label="strict gate 0.05")
    axes[0].axvline(N_BLOCKS, color="#777777", linestyle=":", label="N=4000")
    axes[0].set_xlabel("Planned score blocks N")
    axes[0].set_ylabel("Best-case midpoint LCB ceiling")
    axes[0].set_title("One-sided radius changes feasibility")
    axes[0].grid(True, alpha=0.25)
    axes[0].legend(frameon=False, fontsize=8)

    probabilities = [max(row["tail_probability"], 1e-100) for row in dp_rows]
    labels = [f"start p+={row['initial_positive_probability']:.3f}" for row in dp_rows]
    axes[1].bar(labels, probabilities, color="#72B7B2")
    axes[1].set_yscale("log")
    axes[1].set_ylim(1e-82, 1e-70)
    axes[1].set_ylabel("Exact-DP null false-release probability")
    axes[1].set_title("Two-state chain at N=4000")
    axes[1].tick_params(axis="x", rotation=20)
    axes[1].grid(True, axis="y", which="both", alpha=0.25)
    axes[1].text(
        0.03, 0.04,
        f"Required positive blocks: one-tail {dp_rows[0]['minimum_positive_count']} / {N_BLOCKS}; "
        f"two-tail {_count_threshold('two_sided')} / {N_BLOCKS} (impossible)",
        transform=axes[1].transAxes, fontsize=8,
    )
    fig.suptitle("Pion bounded block-risk IUT: optional one-sided Markov screen")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def _render_readme(*, source_hash: str, curve_hash: str, dp_hash: str,
                   plot_hash: str, curve_rows: list[dict], dp_rows: list[dict]) -> str:
    d = design()
    at_4000 = {tail: lcb_ceiling(N_BLOCKS, tail) for tail in ("two_sided", "upper")}
    stress = {
        tail: lcb_ceiling(N_BLOCKS, tail, failed_fraction=FAILED_STRESS,
                          anchor_shift=ANCHOR_SHIFT_STRESS)
        for tail in ("two_sided", "upper")
    }
    min_blocks = {tail: first_feasible_blocks(tail) for tail in ("two_sided", "upper")}
    dp_body = "\n".join(
        f"| `{row['initial_positive_probability']:.3f}` | `{row['minimum_positive_count']}` | "
        f"`{row['tail_probability']:.9e}` | `{row['total_probability_mass']:.16f}` |"
        for row in dp_rows
    )
    return f"""# Pion target-adaptive IUT one-sided Markov screen

![One-sided Markov sensitivity and two-state null DP](bounded_block_risk_iut_one_sided.png)

## Decision and derivation

For a lower confidence bound, a false release at a fixed null requires the
planned score mean to fluctuate upward. The historical helper used the
two-sided Eq. (3.26) tail factor `2`; the optional `deviation_tail=upper` path
uses the positive-`theta` MGF from the proof of Paulin's non-reversible
Bernstein inequality and removes only that factor. With
`a=2 V_sum/gamma_ps` and `b=10 C M/(k_ps gamma_ps)`, Chernoff's bound at
`theta=u/(2a+bu)` gives

```text
P(S - E[S] >= u) <= exp(-u^2 gamma_ps /
  (8 V_sum + 20 u C M/k_ps)).
```

Thus `log(2 F/alpha_stationary)` becomes `log(F/alpha_stationary)` for this
one-sided event. The two-sided path stays the default. For an IUT, each
component null is tested at the allocated pointwise alpha; if any component
null is true, joint release implies that component falsely released, so no
extra multiplicity factor is required across the IUT components. The adaptive
target interval still uses its separate marginal miss budget.

The frozen planning point is `N=4000`, `gamma_ps>=0.20`, `alpha_score=.04`,
`alpha_anchor=.01`, initial-law `TV=.001`, midpoint `m=1.55` in `[.1,3]`,
strict LCB gate `.05`, and target support `M=.25`, `lambda=.625`. The Markov
event spends stationary alpha `.039`; the finite-plan mean shift is still
`2*lambda*TV=.00125`, and anchor/common-bias terms remain in the original score
units. No input or gate value is changed by this diagnostic.

| Conditional scenario | Two-sided | Upper-tail one-sided |
|---|---:|---:|
| Unit-support radius at N=4000 | `{radius(N_BLOCKS, 'two_sided'):.7f}` | `{radius(N_BLOCKS, 'upper'):.7f}` |
| Best-case LCB ceiling; no failures, zero common-bias | `{at_4000['two_sided']:.7f}` | `{at_4000['upper']:.7f}` |
| Ceiling; 1% failures and common-bias shift `.002` | `{stress['two_sided']:.7f}` | `{stress['upper']:.7f}` |
| First N whose ideal ceiling strictly exceeds `.05` | `{min_blocks['two_sided']}` | `{min_blocks['upper']}` |

The plotted ceiling is `mean_ceiling - lambda*(radius+2*TV) - C`, with planned
failure score `-1`. A ceiling above `.05` only means this necessary feasibility
screen does not rule out a pass. The one-sided route reaches the gate more
comfortably in these declared assumptions, but this is not a coverage, power,
anchor or physical-result guarantee.

## Exact finite-state null check

As a numerical check, a two-state Markov chain has score `+0.25` in state 1 and
`-0.25` in state 0, stationary `P(state 1)=.60`, `P(0→1)=3/25`,
`P(1→1)=23/25`, and eigenvalue `.8`. The exact pseudo-gap is `.36`; planning
uses the conservative lower bound `.20`. Dynamic programming tracks the
positive-state count and terminal state for `N=4000`; this is not Monte Carlo.
The midpoint affine map has `lambda=.625`. To make the strict null gate, the
one-sided path needs at least 3804 positive blocks; the two-sided path would
need 4011, which is impossible. Initial probabilities `.599/.600/.601` probe
both sides of stationarity:

| Initial P(state 1) | Required positive blocks | DP false-release probability | Total probability mass |
|---:|---:|---:|---:|
{dp_body}

The tiny probabilities are deterministic DP values computed in `longdouble`
and should be read as a toy numerical verification of the threshold logic,
not as a coverage certificate for the lattice chain.

## Diagnostic flow and remaining evidence

```text
fixed-null IUT component -> upper-tail concentration event
  -> replace log(2/alpha) with log(1/alpha)
  -> retain score alpha .04 - one path TV .001
  -> keep 2*lambda*TV and anchor/common-bias shift in raw units
  -> compare ideal midpoint ceiling and exact two-state null tail
  -> optional CPU route only; production receipts still required
```

The source theorem states a two-sided bound in Eq. (3.26); its proof derives a
positive-parameter MGF and then applies Markov's inequality. The one-sided
formula above uses that proof step before the two-tail union. [Paulin v5,
Theorem 3.11 and proof](https://arxiv.org/html/1212.2015v5). The initial-law
TV still transfers event probability once per pointwise component, and the
finite-plan mean-shift penalty remains. This candidate does not prove the
production block-chain gap, TV, anchor coverage, `C/R`, or score-map receipt;
it does not enter the evidence adapter. The existing two-sided route remains
the replay baseline, while the one-sided tail choice must be included in a
reviewed immutable decision contract before any production use.

Scenario rows: `{len(curve_rows)}` (`planned/valid/failed/abstained = {len(curve_rows)}/{len(curve_rows)}/0/0`).
DP starting-law rows: `{len(dp_rows)}` (`{len(dp_rows)}/{len(dp_rows)}/0/0`).
Physical score evidence: `0/0/0/0`; `physical_score=null`.

- Diagnostic source SHA-256: `{source_hash}`.
- Scenario CSV SHA-256: `{curve_hash}`.
- Two-state DP CSV SHA-256: `{dp_hash}`.
- Figure SHA-256: `{plot_hash}`.

Pion stays `NOT_READY/UNCERTIFIED`; sealed inputs remain closed.
"""


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite existing output: {output_dir}")
    output_dir.mkdir(parents=True)
    curve_path = output_dir / "midpoint_lcb_sensitivity.csv"
    dp_path = output_dir / "two_state_null_dp.csv"
    plot_path = output_dir / "bounded_block_risk_iut_one_sided.png"
    readme_path = output_dir / "README.md"

    blocks_grid = sorted(set(int(n) for n in np.geomspace(100, 8000, 96))
                         | {N_BLOCKS, 3326, 3327, 4035, 4036})
    curve_rows = []
    for n in blocks_grid:
        for tail in ("two_sided", "upper"):
            curve_rows.append({
                "blocks": n,
                "tail": tail,
                "unit_support_radius": radius(n, tail),
                "best_case_lcb": lcb_ceiling(n, tail),
                "one_percent_failure_shift002_lcb": lcb_ceiling(
                    n, tail, failed_fraction=FAILED_STRESS,
                    anchor_shift=ANCHOR_SHIFT_STRESS,
                ),
                "strict_threshold": THRESHOLD,
            })
    _write_csv(curve_path, curve_rows)

    thresholds = {tail: _count_threshold(tail) for tail in ("two_sided", "upper")}
    dp_rows = []
    for initial_positive in INITIAL_POSITIVE_PROBABILITIES:
        row = exact_markov_positive_count_tail(
            initial_positive=initial_positive,
            minimum_positive_count=thresholds["upper"],
        )
        dp_rows.append(row)
    _write_csv(dp_path, dp_rows)
    _make_plot(plot_path, curve_rows, dp_rows)

    source_path = Path(__file__).resolve()
    source_hash, curve_hash, dp_hash, plot_hash = map(
        sha256, (source_path, curve_path, dp_path, plot_path),
    )
    readme_path.write_text(_render_readme(
        source_hash=source_hash, curve_hash=curve_hash, dp_hash=dp_hash,
        plot_hash=plot_hash, curve_rows=curve_rows, dp_rows=dp_rows,
    ), encoding="utf-8")
    manifest = {
        "schema": "pion-iut-one-sided-markov-screen-v1",
        "evidence_class": "conditional_formula_and_synthetic_dp_only",
        "physical_evidence_denominator": {
            "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
        },
        "scenario_denominator": {
            "planned": len(curve_rows) + len(dp_rows),
            "valid": len(curve_rows) + len(dp_rows), "failed": 0, "abstained": 0,
        },
        "source_sha256": source_hash,
        "artifact_sha256": {
            curve_path.name: curve_hash,
            dp_path.name: dp_hash,
            plot_path.name: plot_hash,
            readme_path.name: sha256(readme_path),
        },
        "two_sided_first_feasible_blocks": first_feasible_blocks("two_sided"),
        "one_sided_first_feasible_blocks": first_feasible_blocks("upper"),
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
