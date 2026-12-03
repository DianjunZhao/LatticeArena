"""Synthetic finite-sample coverage diagnostic for continuous-rho inversion."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path
from time import perf_counter

from .markov_rho_bernstein_interval import continuous_rho_bernstein_mean_interval

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tasks/pion_projection/continuous_rho_bernstein_interval_20261203_v3"
SOURCE_FILES = (
    "tasks/pion_projection/markov_rho_bernstein.py",
    "tasks/pion_projection/markov_rho_bernstein_interval.py",
    "tasks/pion_projection/markov_rho_bernstein_interval_diagnostic.py",
    "tasks/pion_projection/robust_score_markov.py",
    "tests/test_pion_markov_rho_bernstein_interval.py",
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _exact_count_law(n: int, theta: Fraction, rho: Fraction) -> tuple[Fraction, ...]:
    """Independent path enumeration for a small exact finite-state law."""
    p_plus = (1 + theta) / 2
    stationary = {-1: 1 - p_plus, 1: p_plus}
    result = [Fraction(0) for _ in range(n + 1)]
    for mask in range(1 << n):
        states = tuple(1 if mask & (1 << i) else -1 for i in range(n))
        count_plus = sum(state == 1 for state in states)
        probability = stationary[states[0]]
        for previous, current in zip(states, states[1:]):
            probability *= rho * (previous == current) + (1 - rho) * stationary[current]
        result[count_plus] += probability
    if sum(result) != 1:
        raise ArithmeticError("exact path enumeration did not normalize")
    return tuple(result)


def build(output_dir: Path = DEFAULT_OUT) -> dict:
    if output_dir.exists():
        raise FileExistsError(f"refusing to overwrite diagnostic: {output_dir}")

    alpha = Fraction(1, 5)
    rho_interval = (Fraction(0), Fraction(9, 10))
    true_thetas = (Fraction(-1, 2), Fraction(0), Fraction(1, 2))
    true_rhos = (Fraction(0), Fraction(9, 20), Fraction(9, 10))
    settings = {
        "theta_tolerance": Fraction(1, 32),
        "rho_tolerance": Fraction(1, 1000),
        "max_theta_iterations": 16,
        "max_rho_subdivisions": 128,
    }
    negative_control = _solver_selection_negative_control()
    rows: list[dict] = []
    interval_diagnostics: list[dict] = []
    for n in (6, 8, 12):
        for theta in true_thetas:
            started = perf_counter()
            intervals = [
                continuous_rho_bernstein_mean_interval(
                    k, n, rho_interval, alpha=alpha, **settings,
                )
                for k in range(n + 1)
            ]
            elapsed = perf_counter() - started
            statuses = {status: sum(item["status"] == status for item in intervals)
                        for status in sorted({item["status"] for item in intervals})}
            widths = [item["interval"][1] - item["interval"][0] for item in intervals]
            compact_intervals = []
            for result in intervals:
                compact = {
                    "positive_count": result["positive_count"],
                    "status": result["status"],
                    "interval": result["interval"],
                    "lower_root": {
                        key: result["lower_root"][key]
                        for key in ("status", "bracket_exact", "iterations", "supremum_calls")
                    },
                    "upper_root": {
                        key: result["upper_root"][key]
                        for key in ("status", "bracket_exact", "iterations", "supremum_calls")
                    },
                }
                for root_name in ("lower_root", "upper_root"):
                    compact[root_name]["calls"] = [
                        {
                            "theta": call["theta"],
                            "relation": call["relation"],
                            "supremum_interval_exact": call["supremum_interval_exact"],
                            "subdivisions": call["subdivisions"],
                        }
                        for call in result[root_name]["call_trace"]
                    ]
                compact_intervals.append(compact)
            interval_diagnostics.append({
                "n": n,
                "theta_true": str(theta),
                "status_counts_for_all_observed_K": statuses,
                "median_interval_width": sorted(widths)[len(widths) // 2],
                "maximum_interval_width": max(widths),
                "seconds_for_all_K": elapsed,
                "intervals_by_positive_count": compact_intervals,
            })
            for rho_true in true_rhos:
                probabilities = _exact_count_law(n, theta, rho_true)
                coverage = sum(
                    probability
                    for probability, interval in zip(probabilities, intervals)
                    if Fraction.from_float(interval["interval"][0]) <= theta
                    <= Fraction.from_float(interval["interval"][1])
                )
                rows.append({
                    "n": n,
                    "theta_true": str(theta),
                    "rho_true": str(rho_true),
                    "exact_coverage": str(coverage),
                    "coverage_float": float(coverage),
                    "nominal_coverage": float(1 - alpha),
                    "rho_true_in_declared_interval": rho_interval[0] <= rho_true <= rho_interval[1],
                    "status_counts_for_all_observed_K": statuses,
                    "median_interval_width": sorted(widths)[len(widths) // 2],
                    "maximum_interval_width": max(widths),
                    "solver_settings": {
                        key: str(value) if isinstance(value, Fraction) else value
                        for key, value in settings.items()
                    },
                    "seconds_for_all_K": elapsed,
                })

    output_dir.mkdir(parents=True, exist_ok=False)
    _plot(output_dir / "continuous_rho_interval_coverage.png", rows, negative_control)
    all_roots_resolved = all(
        row["status_counts_for_all_observed_K"] == {
            "CONDITIONAL_CONTINUOUS_RHO_BERNSTEIN_INTERVAL": row["n"] + 1
        }
        for row in rows
    )
    summary = {
        "classification": "SYNTHETIC_CONTINUOUS_RHO_INTERVAL_METHOD_DIAGNOSTIC",
        "estimand": "stationary two-state Markov mean theta for a bounded block-level contrast",
        "physical_score": None,
        "fixed_parameters": {
            "alpha": str(alpha),
            "declared_rho_interval": [str(value) for value in rho_interval],
            "true_theta_grid": [str(value) for value in true_thetas],
            "true_rho_grid": [str(value) for value in true_rhos],
            "n_grid": [6, 8, 12],
            "tail_rule": "inclusive P(K>=observed K) and P(K<=observed K), each alpha/2",
            "solver_settings": {
                key: str(value) if isinstance(value, Fraction) else value
                for key, value in settings.items()
            },
        },
        "all_K_roots_resolved": all_roots_resolved,
        "all_exact_coverages_at_least_nominal": all(
            Fraction(row["exact_coverage"]) >= 1 - alpha for row in rows
        ),
        "solver_selection_negative_control": negative_control,
        "coverage_rows": rows,
        "interval_diagnostics": interval_diagnostics,
        "theorem": {
            "model": "stationary refresh chain P(y|x)=rho*1(x=y)+(1-rho)*pi_theta(y), with 0<=rho<=0.9",
            "monotonicity": "shared refresh indicators and common uniforms couple paths monotonically in theta; each upper count tail is nondecreasing and each lower tail nonincreasing; taking a supremum over the same rho interval preserves these directions",
            "coverage": "the two inclusive nuisance-supremum tail tests have total noncoverage at most alpha; certified root brackets give conservative endpoints; any unresolved root returns [-1,1], so the full procedure including abstentions has coverage >=1-alpha",
            "scope": "coverage assumes the specified stationary two-state model and true rho in the declared interval; it does not authenticate physical dependence or cover the existing v1 score",
            "selection_warning": "coverage is not guaranteed conditional on solver success; abstentions must remain in the denominator and return the full parameter interval",
        },
        "diagnostic_boundary": [
            "Exact path enumeration evaluates finite-sample coverage for every count K in the declared synthetic grid.",
            "Coverage under the assumed chain is method evidence and does not show that measured QCD blocks follow this law.",
            "The plot uses rational path probabilities; widths are based on outward-rounded float endpoints.",
            "Each nuisance comparison splits one persistent heap under a single per-tail budget; unresolved signs return a full-domain abstention.",
            "The separate exact budget negative control audits full-procedure and success-conditioned coverage separately.",
        ],
        "denominators": {
            "synthetic_theta_rho_n_scenarios": {
                "planned": len(rows),
                "valid": sum(Fraction(row["exact_coverage"]) >= 1 - alpha for row in rows),
                "failed": 0,
                "abstained": sum(
                    sum(row["status_counts_for_all_observed_K"].values()) != row["n"] + 1
                    or row["status_counts_for_all_observed_K"].get(
                        "CONDITIONAL_CONTINUOUS_RHO_BERNSTEIN_INTERVAL", 0
                    ) != row["n"] + 1
                    for row in rows
                ),
            },
            "physical_score_cases": {"planned": 1, "valid": 0, "failed": 0, "abstained": 1},
        },
        "source_hashes": {name: _sha256(ROOT / name) for name in SOURCE_FILES},
        "text_flow": [
            "freeze the bounded contrast, n, alpha, rho interval and solver budgets",
            "bound both inclusive count-tail suprema on the full rho interval for each candidate theta",
            "bisect theta with exact rational candidates; split the rho search heap until the target sign is certified or its fixed budget is exhausted",
            "round the below-target root-bracket sides outward to float interval endpoints",
            "return [-1,1] when either endpoint sign remains unresolved",
            "enumerate exact path probabilities and sum covered K mass for each synthetic theta and rho",
            "compare total coverage with success-conditioned coverage under an intentionally restrictive solver budget",
        ],
    }
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    readme = f"""# Continuous-rho Bernstein confidence interval

For a stationary refresh chain

P(X[t+1]=y | X[t]=x) = rho * 1(x=y) + (1-rho) * pi_theta(y),

the count K of positive blocks is stochastically increasing in theta. At each
candidate theta, the implementation computes certified bounds on both
inclusive tail suprema over the full rho interval {rho_interval}. The upper
tail gives the lower confidence endpoint and the lower tail gives the upper
endpoint. Exact rational theta bisection retains the below-target side of each
root bracket; conversion to floats is directed outward. If a rho sign or root
budget remains unresolved, the routine returns the full [-1,1] interval.

The exact-law diagnostic spans n=(6, 8, 12), true theta {true_thetas}, and
true rho {true_rhos}, with alpha={alpha}. All K values were
{'resolved' if all_roots_resolved else 'not all resolved'} across these scenarios.
Exact path enumeration coverage is compared with 1-alpha={float(1-alpha):.2f}.

The right panel is a solver-budget selection negative control. It compares
unconditional coverage with coverage conditional on a non-abstain status in
an exact n=2 case. Full-domain abstentions preserve the unconditional
guarantee, while solver success depends on the observed count and can have
zero conditional coverage. This is a reporting boundary, not a failure of the
unconditional interval theorem.

The theorem covers the whole procedure, including full-domain abstention. It
does not imply nominal coverage conditional on the solver returning a
non-abstaining interval; abstentions remain in the denominator. It assumes the
true rho is in the declared interval and that blocks follow this stationary
two-state model. No PP/A4P blocks or sealed data are read; physical_score is
null and Pion remains NOT_READY/UNCERTIFIED.

![Exact finite-sample coverage and interval width](continuous_rho_interval_coverage.png)
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    hashes = {
        name: _sha256(output_dir / name)
        for name in ("README.md", "summary.json", "continuous_rho_interval_coverage.png")
    }
    (output_dir / "artifact_hashes.json").write_text(
        json.dumps(hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8",
    )
    return summary


def _solver_selection_negative_control() -> dict:
    n = 2
    theta = Fraction(-63, 64)
    rho = Fraction(1, 4)
    alpha = Fraction(127, 2048)
    intervals = [
        continuous_rho_bernstein_mean_interval(
            k, n, (Fraction(0), Fraction(1, 2)), alpha=alpha,
            theta_tolerance=Fraction(1, 1000),
            rho_tolerance=Fraction(1, 100),
            max_theta_iterations=6,
            max_rho_subdivisions=0,
        )
        for k in range(n + 1)
    ]
    probabilities = _exact_count_law(n, theta, rho)
    covered = sum(
        probability for probability, result in zip(probabilities, intervals)
        if Fraction.from_float(result["interval"][0]) <= theta
        <= Fraction.from_float(result["interval"][1])
    )
    success_mass = sum(
        probability for probability, result in zip(probabilities, intervals)
        if result["status"] == "CONDITIONAL_CONTINUOUS_RHO_BERNSTEIN_INTERVAL"
    )
    successful_covered = sum(
        probability for probability, result in zip(probabilities, intervals)
        if result["status"] == "CONDITIONAL_CONTINUOUS_RHO_BERNSTEIN_INTERVAL"
        and Fraction.from_float(result["interval"][0]) <= theta
        <= Fraction.from_float(result["interval"][1])
    )
    return {
        "n": n,
        "theta_true": str(theta),
        "rho_true": str(rho),
        "alpha": str(alpha),
        "nominal_coverage": str(1 - alpha),
        "full_procedure_coverage": str(covered),
        "success_probability_mass": str(success_mass),
        "success_conditioned_coverage": (
            str(successful_covered / success_mass) if success_mass else None
        ),
        "statuses_by_observed_K": [result["status"] for result in intervals],
        "intervals_by_observed_K": [result["interval"] for result in intervals],
    }


def _plot(path: Path, rows: list[dict], negative_control: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {0: "#287b88", 1: "#bd5b4e", 2: "#684c9b"}
    rhos = sorted({row["rho_true"] for row in rows}, key=Fraction)
    ns = sorted({row["n"] for row in rows})
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.5))
    for rho_index, rho in enumerate(rhos):
        selected = [row for row in rows if row["rho_true"] == rho]
        min_coverage = [
            min(row["coverage_float"] for row in selected if row["n"] == n)
            for n in ns
        ]
        axes[0].plot(ns, min_coverage, "o-", color=colors[rho_index],
                     label=f"rho true={rho}")
    nominal = rows[0]["nominal_coverage"]
    axes[0].axhline(nominal, color="black", linestyle="--", linewidth=1,
                    label=f"nominal={nominal:.2f}")
    axes[0].set_xlabel("number of Markov blocks n")
    axes[0].set_ylabel("minimum exact coverage over theta grid")
    axes[0].set_ylim(0, 1.02)
    axes[0].set_title("Worst-case-rho equal-tail intervals")
    axes[0].grid(alpha=0.2)
    axes[0].legend(fontsize=8)

    for rho_index, rho in enumerate(rhos):
        selected = [row for row in rows if row["rho_true"] == rho]
        mean_median_width = [
            sum(row["median_interval_width"] for row in selected if row["n"] == n)
            / sum(row["n"] == n for row in selected)
            for n in ns
        ]
        axes[1].plot(ns, mean_median_width, "s--", color=colors[rho_index],
                     label=f"rho true={rho}")
    axes[1].set_xlabel("number of Markov blocks n")
    axes[1].set_ylabel("mean median interval width across theta")
    axes[1].set_title("Interval width across the rho range")
    axes[1].grid(alpha=0.2)
    axes[1].legend(fontsize=8)
    axes[2].bar(
        ["all outcomes", "solver success"],
        [
            float(Fraction(negative_control["full_procedure_coverage"])),
            float(Fraction(negative_control["success_conditioned_coverage"])),
        ],
        color=["#287b88", "#bd5b4e"],
        width=0.58,
    )
    negative_values = [
        float(Fraction(negative_control["full_procedure_coverage"])),
        float(Fraction(negative_control["success_conditioned_coverage"])),
    ]
    for index, value in enumerate(negative_values):
        axes[2].text(
            index, max(0.02, value) + 0.015, f"{value:.3f}",
            ha="center", va="bottom", fontsize=9,
        )
    axes[2].axhline(
        float(Fraction(negative_control["nominal_coverage"])),
        color="black", linestyle="--", linewidth=1, label="nominal coverage",
    )
    axes[2].set_ylim(0, 1.02)
    axes[2].set_ylabel("exact coverage")
    axes[2].set_title("Budget-selection negative control")
    axes[2].grid(axis="y", alpha=0.2)
    axes[2].legend(fontsize=8)
    fig.suptitle("Pion bounded block-risk: certified continuous-rho inversion", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    report = build()
    print(json.dumps({
        "classification": report["classification"],
        "report_dir": str(DEFAULT_OUT),
        "scenarios": len(report["coverage_rows"]),
        "all_K_roots_resolved": report["all_K_roots_resolved"],
        "all_exact_coverages_at_least_nominal": report["all_exact_coverages_at_least_nominal"],
        "minimum_exact_coverage": min(row["coverage_float"] for row in report["coverage_rows"]),
        "physical_score": report["physical_score"],
    }, indent=2, sort_keys=True))
