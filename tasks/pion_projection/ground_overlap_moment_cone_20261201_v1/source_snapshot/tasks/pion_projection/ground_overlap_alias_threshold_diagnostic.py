"""Exact overlap-floor threshold for a saved positive-spectrum alias pair."""
from __future__ import annotations

import hashlib
import json
import math
import shutil
from fractions import Fraction
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tasks.pion_projection.bounded_block_risk_iut_support_bound import (
    iut_best_case_support_bound,
    minimum_blocks_for_adaptive_support_feasibility,
)
from tasks.pion_projection.third_moment_nonidentifiability_diagnostic import (
    BASE_NODES,
    BASE_WEIGHTS,
    GROUND_NODE,
    GROUND_WEIGHT,
    LAGRANGE_AT_GROUND,
    _moments,
)


ROOT = Path(__file__).resolve().parents[2]
TASK = Path(__file__).resolve().parent
CONTRACT_PATH = TASK / "bounded_block_risk_contract_v1.json"
DEFAULT_OUT = TASK / "ground_overlap_alias_threshold_20261201_v2"
SOURCE_PATHS = {
    "tasks/pion_projection/ground_overlap_alias_threshold_diagnostic.py": Path(__file__),
    "tasks/pion_projection/third_moment_nonidentifiability_diagnostic.py": (
        TASK / "third_moment_nonidentifiability_diagnostic.py"
    ),
    "tasks/pion_projection/bounded_block_risk_iut_support_bound.py": (
        TASK / "bounded_block_risk_iut_support_bound.py"
    ),
    "tasks/pion_projection/bounded_block_risk_markov_varying.py": (
        TASK / "bounded_block_risk_markov_varying.py"
    ),
    "tasks/pion_projection/bounded_block_risk_contract_v1.json": CONTRACT_PATH,
    "tests/test_pion_ground_overlap_alias_threshold.py": (
        ROOT / "tests/test_pion_ground_overlap_alias_threshold.py"
    ),
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _fraction_text(value: Fraction) -> str:
    return f"{value.numerator}/{value.denominator}"


def _score_gate(contract: dict[str, Any]) -> dict[str, Any]:
    selected = contract["selected_protocol"]
    score = selected["score"]
    dependence = selected["dependence_design"]
    family = selected["comparison_family"]
    domain = score["prediction_domain"]
    r = float(score["R"])
    target = (float(domain[0]) + float(domain[1])) / 2.0
    common = {
        "target": target,
        "prediction_domain": domain,
        "score_scale_R": r,
        "gamma_ps_lower": float(dependence["gamma_ps_lower_bound_requirement"]),
        "alpha_score": float(family["alpha_score"]),
        "initial_law_tv_bound": float(
            dependence["post_burn_in_tv_bound_per_comparison"]
        ),
        "threshold": float(score["normalized_effect_threshold"]),
    }
    selected_n = int(dependence["planned_scored_blocks"])
    rows = []
    for blocks in (selected_n, selected_n + 36):
        result = iut_best_case_support_bound(
            blocks=blocks, failed_fraction=0.0, anchor_score_shift_bound=0.0,
            **common,
        )
        rows.append({
            "planned_blocks": blocks,
            "adaptive_lcb_ceiling": result["target_adaptive_support_lcb_ceiling"],
            "legacy_lcb_ceiling": result["legacy_support_only_lcb_ceiling"],
            "strict_threshold": result["threshold"],
            "adaptive_can_pass": result["target_adaptive_can_pass_at_target"],
            "interpretation": result["interpretation"],
        })
    minimum_n = minimum_blocks_for_adaptive_support_feasibility(**common)
    return {
        "settings": {**common, "planned_blocks": selected_n,
                     "planned_failures": 0, "anchor_score_shift_bound": 0.0},
        "rows": rows,
        "minimum_blocks_to_exceed_strict_threshold": minimum_n,
    }


def _overlap_rows() -> list[dict[str, Any]]:
    thresholds = (
        Fraction(0), Fraction(1, 64), Fraction(1, 32), Fraction(17, 512),
        Fraction(1, 16), Fraction(1, 8), Fraction(1, 4), Fraction(5, 16),
    )
    base_w = BASE_WEIGHTS[0]
    alternative_w = GROUND_WEIGHT
    rows = []
    for eta in thresholds:
        base_allowed = eta <= base_w
        alternative_allowed = eta <= alternative_w
        rows.append({
            "eta_floor": _fraction_text(eta),
            "eta_float": float(eta),
            "base_ground_weight": _fraction_text(base_w),
            "alternative_ground_weight": _fraction_text(alternative_w),
            "base_witness_allowed": base_allowed,
            "alternative_alias_allowed": alternative_allowed,
            "pair_retained": base_allowed and alternative_allowed,
            "status": (
                "BOTH_WITNESSES_RETAINED" if base_allowed and alternative_allowed
                else "ALTERNATIVE_ALIAS_EXCLUDED_BASE_RETAINED" if base_allowed
                else "BOTH_SAVED_WITNESSES_EXCLUDED"
            ),
        })
    return rows


def _plot(summary: dict[str, Any], path: Path) -> None:
    weights = summary["weights"]
    eta_rows = summary["eta_sensitivity"]
    mass = summary["mass_budget"]
    score = summary["score_chain_midpoint_gate"]
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 5.0),
                             gridspec_kw={"width_ratios": [1.15, 0.9, 1.15]})

    ax = axes[0]
    eta_alt = float(Fraction(weights["alternative_ground_weight"]))
    eta_base = float(Fraction(weights["base_ground_weight"]))
    grid = np.linspace(0.0, 0.30, 301)
    ax.plot(grid, np.full_like(grid, eta_base), color="#2f6f9f", lw=2,
            label=r"base $w_0=1/4$")
    ax.plot(grid, np.full_like(grid, eta_alt), color="#b44a3a", lw=2,
            label=r"alias $w_0=1/32$")
    ax.fill_between(grid, 0.0, eta_alt, color="#d7e8f3", alpha=0.65,
                    label="both satisfy floor")
    ax.fill_between(grid, eta_alt, eta_base, where=(grid > eta_alt),
                    color="#f8ddd5", alpha=0.7,
                    label="only base still satisfies")
    ax.axvline(eta_alt, color="#b44a3a", linestyle="--")
    ax.axvline(eta_base, color="#2f6f9f", linestyle=":")
    ax.set_xlim(0.0, 0.30)
    ax.set_ylim(0.0, 0.29)
    ax.set_xlabel(r"claimed floor $\eta$ on t=4-normalized ground weight")
    ax.set_ylabel("ground-state spectral weight")
    ax.set_title("Exact threshold for this alias pair")
    ax.grid(alpha=0.22)
    ax.legend(fontsize=7.5, loc="upper right")
    ax.text(0.035, 0.075,
            r"$\eta=1/32$ still admits alias" + "\n" + r"only $\eta>1/32$ excludes it",
            fontsize=8, color="#71352d")

    ax = axes[1]
    ax.bar([0, 1], [mass["alias_ground_energy_gap"], mass["allowed_two_sided_width"]],
           color=["#b44a3a", "#528b6b"], width=0.58)
    ax.set_xticks([0, 1], ["saved alias\ngap", r"$2C$ budget"])
    ax.set_ylabel(r"ground-mass width ($a_t m_\pi$)")
    ax.set_title("One alias exceeds the C budget")
    ax.grid(axis="y", alpha=0.22)
    for x, value in enumerate([mass["alias_ground_energy_gap"],
                                mass["allowed_two_sided_width"]]):
        ax.text(x, value + 0.006, f"{value:.4f}", ha="center", fontsize=9)

    ax = axes[2]
    rows = score["rows"]
    y = np.arange(len(rows))
    values = [row["adaptive_lcb_ceiling"] for row in rows]
    ax.barh(y, values, color=["#8e6c9f", "#568b6b"])
    ax.axvline(rows[0]["strict_threshold"], color="#b44a3a", linestyle="--",
               label="strict 0.05 gate")
    ax.set_yticks(y, [f"N={row['planned_blocks']}" for row in rows])
    ax.set_xlabel("best-case adaptive LCB ceiling")
    ax.set_title("N=4000 still misses midpoint gate")
    ax.grid(axis="x", alpha=0.22)
    ax.legend(fontsize=8, loc="lower right")
    for index, value in enumerate(values):
        ax.text(value + 0.0005, index, f"{value:.6f}", va="center", fontsize=8)

    fig.suptitle("Pion overlap floor removes one alias but cannot certify release", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build(output: str | Path = DEFAULT_OUT) -> dict[str, Any]:
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    contract = json.loads(CONTRACT_PATH.read_text(encoding="utf-8"))
    adjusted = tuple(
        weight - GROUND_WEIGHT * coefficient
        for weight, coefficient in zip(BASE_WEIGHTS, LAGRANGE_AT_GROUND)
    )
    alt_nodes = (GROUND_NODE, *BASE_NODES)
    alt_weights = (GROUND_WEIGHT, *adjusted)
    if _moments(BASE_NODES, BASE_WEIGHTS, 3) != _moments(alt_nodes, alt_weights, 3):
        raise AssertionError("the saved alias pair no longer shares exact moments m0..m3")
    if sum(BASE_WEIGHTS) != sum(alt_weights) or any(weight <= 0 for weight in alt_weights):
        raise AssertionError("the saved alias pair must remain positive and normalized")

    base_energy = math.acosh(float(min(BASE_NODES)))
    alias_energy = math.acosh(float(GROUND_NODE))
    mass_gap = base_energy - alias_energy
    selected = contract["selected_protocol"]
    anchor = selected["anchor_design"]
    score_budget = {
        "score_scale_R": float(selected["score"]["R"]),
        "C_over_R_max": float(anchor["common_bias_bound_C_max_over_R"]),
    }
    score_budget["C_max"] = score_budget["score_scale_R"] * score_budget["C_over_R_max"]
    score_budget["allowed_two_sided_width"] = 2.0 * score_budget["C_max"]
    score_budget["alias_gap_over_allowed_width"] = (
        mass_gap / score_budget["allowed_two_sided_width"]
    )
    eta_rows = _overlap_rows()
    score_gate = _score_gate(contract)
    summary = {
        "schema": "pion-ground-overlap-alias-threshold-v1",
        "status": "EXACT_ALIAS_FLOOR_THRESHOLD_AND_RELEASE_BOUNDARY",
        "witness": {
            "moments_m0_to_m3_equal_exactly": True,
            "base_ground_node": _fraction_text(min(BASE_NODES)),
            "base_ground_weight": _fraction_text(BASE_WEIGHTS[0]),
            "base_ground_energy": base_energy,
            "alternative_ground_node": _fraction_text(GROUND_NODE),
            "alternative_ground_weight": _fraction_text(GROUND_WEIGHT),
            "alternative_ground_energy": alias_energy,
            "ground_energy_gap": mass_gap,
        },
        "weights": {
            "base_ground_weight": _fraction_text(BASE_WEIGHTS[0]),
            "alternative_ground_weight": _fraction_text(GROUND_WEIGHT),
        },
        "minimum_strict_eta_to_exclude_saved_alias": {
            "threshold": _fraction_text(GROUND_WEIGHT),
            "threshold_float": float(GROUND_WEIGHT),
            "rule": "the lower floor is inclusive, so eta=1/32 retains the alternative; any eta>1/32 excludes this witness",
            "base_still_allowed_through": _fraction_text(BASE_WEIGHTS[0]),
        },
        "eta_sensitivity": eta_rows,
        "mass_budget": score_budget | {
            "alias_ground_energy_gap": mass_gap,
            "units": "a_t m_pi",
        },
        "score_chain_midpoint_gate": score_gate,
        "formula_scenario_denominators": {
            "overlap_floor_scenarios": {
                "planned": len(eta_rows), "valid": len(eta_rows), "failed": 0, "abstained": 0,
                "unit": "exact eta eligibility check for the two saved witnesses",
            },
            "score_gate_scenarios": {
                "planned": len(score_gate["rows"]), "valid": len(score_gate["rows"]),
                "failed": 0, "abstained": 0,
                "unit": "deterministic best-case support-bound call",
            },
            "physical_anchor_and_score_evidence": {
                "planned": 1, "valid": 0, "failed": 0, "abstained": 1,
            },
        },
        "physical_score": None,
        "sealed_inputs_opened": False,
    }
    for name, source in SOURCE_PATHS.items():
        shutil.copyfile(source, out / ("snapshot_" + Path(name).name))
    _plot(summary, out / "overlap_alias_and_midpoint_gate.png")
    protocol = {
        **summary,
        "source_hashes": {name: _sha256(path) for name, path in SOURCE_PATHS.items()},
        "interpretation_limits": [
            "An eta floor above 1/32 removes this one alternative witness and does not prove uniqueness over all positive spectra with the same moments.",
            "Eta is the normalized t=4 ground spectral weight in the toy moment representation; a production eta requires independent anchor/source evidence.",
            "The C/R comparison uses the selected design C/R<=0.01 and measures only whether the saved pair exceeds the two-sided width allowance; it is not a global common-bias proof.",
            "The N=4000 score-chain ceiling is a deterministic best-case bound under assumed gamma and TV, before any nonzero anchor shift or failure fraction; it remains below the strict gate even if eta removes the alias.",
            "The N=4036 value only clears the threshold by a tiny best-case margin and is not a recommended production sample size or power guarantee.",
        ],
    }
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2, sort_keys=True) + "\n",
                                         encoding="utf-8")
    (out / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n",
                                       encoding="utf-8")
    rows = []
    for row in eta_rows:
        rows.append({"kind": "eta_floor", **row})
    for row in score_gate["rows"]:
        rows.append({"kind": "score_midpoint", **row})
    (out / "scenario_results.csv").write_text(
        "kind,eta_floor,eta_float,status,base_witness_allowed,alternative_alias_allowed,pair_retained,planned_blocks,adaptive_lcb_ceiling,strict_threshold,adaptive_can_pass\n"
        + "".join(
            f"{row.get('kind')},{row.get('eta_floor','')},{row.get('eta_float','')},"
            f"{row.get('status','')},{row.get('base_witness_allowed','')},"
            f"{row.get('alternative_alias_allowed','')},{row.get('pair_retained','')},"
            f"{row.get('planned_blocks','')},{row.get('adaptive_lcb_ceiling','')},"
            f"{row.get('strict_threshold','')},{row.get('adaptive_can_pass','')}\n"
            for row in rows
        ), encoding="utf-8",
    )
    readme = [
        "# Pion ground-overlap floor versus a positive-spectrum alias",
        "",
        "**Exact synthetic moment diagnostic plus a frozen analytic score-gate calculation.** No Pion correlators, anchor chain, E-reference, sealed inputs, GPU, or QUDA data were read. `physical_score=null`.",
        "",
        "## Exact overlap threshold",
        "",
        "The saved positive spectra have exactly equal rational moments `m0..m3`. The base ground node/weight is `3/2, 1/4`; the alternative is `5/4, 1/32`. Because the overlap condition is inclusive (`w0 >= eta`), the alternative still satisfies `eta=1/32`. It is excluded only for `eta>1/32`; the base witness remains eligible through `eta=1/4`. Above `1/4` this pair no longer contains either witness. This threshold answers only when this particular alias pair is removed.",
        "",
        "|eta floor|base allowed|alternative allowed|pair remains|",
        "|---:|:---:|:---:|:---:|",
    ]
    for row in eta_rows:
        readme.append(
            f"|{row['eta_floor']}|{row['base_witness_allowed']}|"
            f"{row['alternative_alias_allowed']}|{row['pair_retained']}|"
        )
    readme.extend([
        "",
        f"The ground energies from these exact witness spectra are `{base_energy:.12f}` and `{alias_energy:.12f}` `a_t m_pi`; their gap is `{mass_gap:.12f}`. The selected common-bias design has `C/R={score_budget['C_over_R_max']:.3f}`, `R={score_budget['score_scale_R']:.1f}`, so the two-sided width allowance is `2C={score_budget['allowed_two_sided_width']:.3f}`. The alias gap is `{score_budget['alias_gap_over_allowed_width']:.3f}×` that width allowance. If `eta<=1/32`, this witness pair alone prevents the moment-only set from meeting that width. If `eta>1/32`, this pair is removed, but other spectra may still widen the feasible set; no global `C` bound follows.",
        "",
        "![Overlap floor, C budget, and N=4000 midpoint release screen](overlap_alias_and_midpoint_gate.png)",
        "",
        "## The score-chain gate is separate",
        "",
    ])
    for row in score_gate["rows"]:
        readme.append(
            f"- `N={row['planned_blocks']}`: best-case adaptive LCB ceiling "
            f"`{row['adaptive_lcb_ceiling']:.8f}` against strict threshold "
            f"`{row['strict_threshold']:.2f}`; can pass under this ceiling: `{row['adaptive_can_pass']}`."
        )
    readme.extend([
        "",
        f"Under the frozen planning assumptions, the first block count whose idealized ceiling exceeds 0.05 is `{score_gate['minimum_blocks_to_exceed_strict_threshold']}`. The `N=4000` midpoint is already ruled out in the most favorable score-mean case; removing the spectral alias does not repair that score-chain limit. `N=4036` only clears by a tiny theoretical margin and omits failures, anchor shift, and power uncertainty.",
        "",
        "## Text flow and denominators",
        "",
        "`exact shared moments -> compare eta with exact witness weights -> eta>1/32 removes this alternative only -> compare remaining full feasible set against 2C -> separately check best-case N=4000 midpoint LCB -> production still abstains without independent eta/C/reference/gap/TV receipts`",
        "",
        f"Exact eta scenarios P/V/F/A=`{len(eta_rows)}/{len(eta_rows)}/0/0`; midpoint support-bound calls P/V/F/A=`{len(score_gate['rows'])}/{len(score_gate['rows'])}/0/0`; physical anchor+score evidence=`1/0/0/1`. These are formula/witness counts, not measured samples or coverage. The floor, `C/R`, Markov gap/TV, and spectral moments all remain unverified for the physical ensemble.",
        "",
        "## What remains open",
        "",
        "A production `eta` must be a lower confidence bound on the same normalized spectral ground overlap under a source-bound, candidate-blind anchor receipt. Even a valid `eta>1/32` only eliminates the displayed alternative; a rigorous identified-set calculation must optimize the full positive moment cone with the overlap floor and outward moment boxes, then show the resulting target bias fits within `C/R<=0.01`. The score-chain support gate is an independent requirement. Pion remains `NOT_READY/UNCERTIFIED`, `physical_score=null`, sealed inputs closed.",
        "",
    ])
    (out / "README.md").write_text("\n".join(readme), encoding="utf-8")
    payloads = [
        "README.md", "protocol.json", "summary.json", "scenario_results.csv",
        "overlap_alias_and_midpoint_gate.png",
        *["snapshot_" + Path(name).name for name in SOURCE_PATHS],
    ]
    (out / "artifact_hashes.json").write_text(json.dumps({
        name: _sha256(out / name) for name in payloads
    }, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return protocol


if __name__ == "__main__":
    result = build()
    print(json.dumps({
        "output": str(DEFAULT_OUT),
        "status": result["status"],
        "overlap_threshold": result["minimum_strict_eta_to_exclude_saved_alias"],
        "score_gate": result["score_chain_midpoint_gate"],
    }, indent=2, sort_keys=True))
