"""Deterministic feasibility diagnostic for target-specific Pion IUT support."""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.pion_projection.bounded_block_risk_iut_support_bound import (
    iut_best_case_support_bound,
    minimum_blocks_for_adaptive_support_feasibility,
)
from tasks.pion_projection.bounded_block_risk_markov_varying import (
    time_varying_markov_radius_from_gap_bound,
)


TASK_DIR = Path(__file__).resolve().parent
ROOT = TASK_DIR.parents[1]
DEFAULT_OUT = TASK_DIR / "bounded_block_risk_iut_support_bound_20261201_v1"
DOMAIN = [0.1, 3.0]
SCORE_SCALE_R = 2.9
GAMMA_PS = 0.20
ALPHA_SCORE = 0.04
ALPHA_ANCHOR = 0.01
TV = 0.001
THRESHOLD = 0.05
ANCHOR_SCORE_SHIFT = 0.0
FAILED_FRACTION = 0.0
_SOURCES = {
    "diagnostic": Path(__file__),
    "support_bound": TASK_DIR / "bounded_block_risk_iut_support_bound.py",
    "markov_radius": TASK_DIR / "bounded_block_risk_markov_varying.py",
    "tests": ROOT / "tests/test_pion_iut_support_bound.py",
}


def _sha(payload: bytes) -> str:
    return sha256(payload).hexdigest()


def _write_json(path: Path, data: object) -> None:
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"refusing to write empty report table: {path.name}")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _scenario(*, blocks: int, t: float, failed_fraction: float = 0.0,
              anchor_shift: float = 0.0) -> dict[str, object]:
    target = DOMAIN[0] + t * (DOMAIN[1] - DOMAIN[0])
    return iut_best_case_support_bound(
        blocks=blocks, target=target, prediction_domain=DOMAIN,
        score_scale_R=SCORE_SCALE_R, gamma_ps_lower=GAMMA_PS,
        alpha_score=ALPHA_SCORE, initial_law_tv_bound=TV,
        failed_fraction=failed_fraction,
        anchor_score_shift_bound=anchor_shift, threshold=THRESHOLD,
    )


def _minimum_legacy_blocks() -> int | None:
    def can_pass(blocks: int) -> bool:
        result = _scenario(blocks=blocks, t=0.5)
        return float(result["legacy_support_only_lcb_ceiling"]) > THRESHOLD

    upper = 1
    while upper < 10_000_000 and not can_pass(upper):
        upper *= 2
    if upper >= 10_000_000 and not can_pass(upper):
        return None
    lower = upper // 2 + 1
    while lower < upper:
        midpoint = (lower + upper) // 2
        if can_pass(midpoint):
            upper = midpoint
        else:
            lower = midpoint + 1
    return lower


def build(output: str | Path = DEFAULT_OUT) -> Path:
    out = Path(output)
    if out.exists():
        raise FileExistsError(f"refusing to overwrite existing Pion diagnostic: {out}")
    out.mkdir(parents=True)

    grid_rows: list[dict[str, object]] = []
    t_values = np.linspace(0.0, 1.0, 201)
    for blocks in (4000, 4036):
        for t in t_values:
            result = _scenario(blocks=blocks, t=float(t))
            grid_rows.append({
                "planned_blocks": blocks,
                "normalized_target_t": float(t),
                "target_mass": DOMAIN[0] + float(t) * SCORE_SCALE_R,
                "valid_score_abs_bound_M": result["support"]["valid_score_abs_bound"],
                "adaptive_rescale": result["support"]["score_affine_rescale"],
                "best_case_planned_mean": result["best_case_planned_mean_ceiling"],
                "legacy_best_case_lcb_ceiling": result["legacy_support_only_lcb_ceiling"],
                "adaptive_best_case_lcb_ceiling": result["target_adaptive_support_lcb_ceiling"],
                "threshold": THRESHOLD,
            })
    _write_csv(out / "target_grid.csv", grid_rows)

    central_rows: list[dict[str, object]] = []
    for blocks in (4000, 4035, 4036, 7997):
        for failed_fraction, anchor_shift in ((0.0, 0.0), (0.01, 0.0), (0.0, 0.01)):
            result = _scenario(
                blocks=blocks, t=0.5, failed_fraction=failed_fraction,
                anchor_shift=anchor_shift,
            )
            central_rows.append({
                "planned_blocks": blocks,
                "failed_fraction": failed_fraction,
                "anchor_score_shift_bound": anchor_shift,
                "best_case_mean_ceiling": result["best_case_planned_mean_ceiling"],
                "legacy_lcb_ceiling": result["legacy_support_only_lcb_ceiling"],
                "adaptive_lcb_ceiling": result["target_adaptive_support_lcb_ceiling"],
                "adaptive_can_pass": result["target_adaptive_can_pass_at_target"],
                "threshold": THRESHOLD,
            })
    _write_csv(out / "midpoint_sensitivity.csv", central_rows)

    minimum_adaptive = minimum_blocks_for_adaptive_support_feasibility(
        target=1.55, prediction_domain=DOMAIN, score_scale_R=SCORE_SCALE_R,
        gamma_ps_lower=GAMMA_PS, alpha_score=ALPHA_SCORE,
        initial_law_tv_bound=TV, threshold=THRESHOLD,
    )
    minimum_legacy = _minimum_legacy_blocks()
    radius = time_varying_markov_radius_from_gap_bound(
        blocks=4000, gamma_ps_lower=GAMMA_PS, family=1,
        alpha_stationary=ALPHA_SCORE - TV,
    )
    summary = {
        "estimand": "optimistic pointwise LCB ceiling under bounded block scores",
        "settings": {
            "prediction_domain": DOMAIN,
            "score_scale_R": SCORE_SCALE_R,
            "gamma_ps_lower_planning_value": GAMMA_PS,
            "alpha_score": ALPHA_SCORE,
            "alpha_anchor": ALPHA_ANCHOR,
            "initial_law_tv_planning_value": TV,
            "target_threshold": THRESHOLD,
            "planned_score_blocks": 4000,
            "planned_failures": 0,
            "anchor_score_shift_bound": ANCHOR_SCORE_SHIFT,
        },
        "midpoint": {
            "physical_target_mass": 1.55,
            "normalized_t": 0.5,
            "M": 0.25,
            "adaptive_rescale": 0.625,
            "base_markov_radius_at_4000": radius["radius"],
            "base_radius_plus_2TV": radius["radius"] + 2.0 * TV,
            "legacy_best_case_lcb_ceiling": _scenario(blocks=4000, t=0.5)[
                "legacy_support_only_lcb_ceiling"
            ],
            "adaptive_best_case_lcb_ceiling": _scenario(blocks=4000, t=0.5)[
                "target_adaptive_support_lcb_ceiling"
            ],
            "adaptive_minimum_blocks_to_exceed_threshold": minimum_adaptive,
            "legacy_minimum_blocks_to_exceed_threshold": minimum_legacy,
        },
        "claim_boundary": (
            "At a target with ceiling <= threshold, no observed path can pass under these assumptions. "
            "A ceiling > threshold is only necessary, not sufficient; no coverage or physical chain is certified."
        ),
        "physical_measurements": 0,
        "physical_score": None,
        "sealed_inputs_opened": False,
    }
    _write_json(out / "summary.json", summary)

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8), constrained_layout=True)
    for blocks, linestyle, color in ((4000, "-", "#a3443d"), (4036, "--", "#276b97")):
        rows = [row for row in grid_rows if row["planned_blocks"] == blocks]
        t = np.array([float(row["normalized_target_t"]) for row in rows])
        adaptive = np.array([float(row["adaptive_best_case_lcb_ceiling"]) for row in rows])
        axes[0].plot(t, adaptive, linestyle=linestyle, color=color,
                     label=f"target-adaptive, N={blocks}")
    legacy = np.array([float(row["legacy_best_case_lcb_ceiling"])
                       for row in grid_rows if row["planned_blocks"] == 4000])
    axes[0].plot(t_values, legacy, color="#656565", linestyle=":",
                 label="current support-only, N=4000")
    for ax in axes:
        ax.axhline(THRESHOLD, color="black", linestyle="-.", label="strict gate = 0.05")
        ax.set_xlabel("normalized target position t")
        ax.set_ylabel("best-case LCB ceiling")
        ax.grid(alpha=0.25)
    axes[0].axvline(0.5, color="#777777", linestyle=":", alpha=0.7)
    axes[0].set_title("Optimistic LCB ceilings across target domain")
    axes[0].legend(fontsize=8)

    blocks_to_show = (4000, 4035, 4036, 7997)
    adaptive_values = [float(_scenario(blocks=n, t=0.5)[
        "target_adaptive_support_lcb_ceiling"
    ]) for n in blocks_to_show]
    legacy_values = [float(_scenario(blocks=n, t=0.5)[
        "legacy_support_only_lcb_ceiling"
    ]) for n in blocks_to_show]
    positions = np.arange(len(blocks_to_show))
    axes[1].plot(positions, adaptive_values, "o-", color="#276b97",
                 label="target-adaptive")
    axes[1].plot(positions, legacy_values, "s--", color="#656565",
                 label="current support-only")
    for index, value in enumerate(adaptive_values):
        offset = (-18, -16) if index == 3 else (0, 9 if index == 1 else -16)
        axes[1].annotate(
            f"{value:.5f}", (positions[index], value),
            xytext=offset, textcoords="offset points",
            ha="right" if index == 3 else "center", fontsize=8, color="#1c5378",
        )
    axes[1].set_xticks(positions, [str(n) for n in blocks_to_show])
    axes[1].set_xlabel("planned score blocks N (target t=0.5)")
    axes[1].set_title("Strict threshold feasibility at midpoint")
    axes[1].legend(fontsize=8)
    fig.suptitle("Pion bounded-score IUT: analytic best-case screen, not calibration")
    fig.savefig(out / "support_feasibility.png", dpi=180)
    plt.close(fig)

    protocol = {
        "schema": "pion-iut-target-support-feasibility-v1",
        "purpose": "deterministic formula screen; no synthetic paths or physical measurements",
        "score_support": {
            "coordinate": "t=(m-L)/(U-L)",
            "valid_score_abs_bound": "M(t)=max(t^2,(1-t)^2)",
            "valid_and_failed_planned_support": "valid [-M,M], failed=-1",
            "adaptive_affine_scale": "lambda(t)=(1+M(t))/2",
            "best_case_planned_mean_with_failure_fraction_f": "(1-f)M(t)-f",
        },
        "bounds": {
            "legacy": "mean_ceiling - radius - 2*TV - anchor_shift",
            "adaptive": "mean_ceiling - lambda(t)*(radius+2*TV) - anchor_shift",
            "radius_method": "existing Eq.(3.26) support-gap implementation, family=1, alpha_stationary=alpha_score-TV",
            "gate": "strict LCB > 0.05",
        },
        "inputs": summary["settings"],
        "random_seed": None,
        "planned_valid_failed_abstained_physical_blocks": [0, 0, 0, 0],
        "sealed_inputs_opened": False,
    }
    _write_json(out / "protocol.json", protocol)
    readme = """# Pion target-specific support feasibility diagnostic

This is a deterministic analytic screen, not a simulation or physical measurement. For the clipped squared-error contrast,

```text
s(m) = ((m-r)^2 - (m-c)^2) / R^2,  t=(m-L)/(U-L)
M(t) = max(t^2, (1-t)^2)
```

When `r,c,m` lie in the frozen prediction domain and its width is at most `R`, a valid block has `|s(m)| <= M(t)`. A failed planned block remains `-1`. Mapping the wider support `[-1,M(t)]` to `[-1,1]` scales the existing support-gap Markov radius and the finite-plan mean-TV penalty by `lambda(t)=(1+M(t))/2`; the separately budgeted anchor/common-bias shift stays in original score units. The report compares the resulting optimistic LCB ceiling with the current support-only route.

At `m=1.55` (`t=0.5`), `M=0.25` and `lambda=0.625`. With the declared planning values `N=4000`, `gamma_ps>=0.20`, `alpha_score=.04`, and `TV=.001`, the existing Eq. (3.26) radius is `0.3200230947`. Even if every valid score attained its maximum and there were no failures or anchor shift, the current bound's best-case LCB ceiling is `-0.0720231`; the target-adaptive candidate raises it to `0.0487356`, still below the strict `.05` gate. The same idealized candidate first exceeds the gate at `N=4036` (`0.0500252`); this is only a necessary feasibility threshold, not an adequate production plan or power guarantee.

The left panel shows these ceilings across target position; the right panel shows the strict-threshold screen at the midpoint. If a reported target set contains `t=.5`, the `N=4000` target-adaptive route cannot jointly pass under the declared bounds regardless of observed predictions. A ceiling above `.05` only means a pass is not ruled out by this particular support bound. No `gamma_ps`, TV, anchor coverage, common-bias, E-reference, source identity, or physical score is certified here; Pion stays `NOT_READY/UNCERTIFIED`, `physical_score=null`, and sealed inputs remain closed.

The existing IUT reducer is unchanged. Any implementation of the target-adaptive route still needs an independently reviewed per-target score schedule and hash binding, a concavity/endpoint proof in the random-target-set argument, failure-denominator tests, and independent coverage receipts before entering the evidence adapter.
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    _write_json(out / "source_hashes.json", {
        name: _sha(path.read_bytes()) for name, path in _SOURCES.items()
    })
    _write_json(out / "artifact_hashes.json", {
        path.name: _sha(path.read_bytes()) for path in sorted(out.iterdir())
        if path.is_file() and path.name != "artifact_hashes.json"
    })
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    print(build(args.out))


if __name__ == "__main__":
    main()
