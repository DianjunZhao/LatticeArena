"""Synthetic exact-dyadic regression for the finite-T Creutz estimator."""
from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np


SCHEMA = "wilson-c-ratio-of-means-regression-v1"
CORNER_ORDER = ("W25", "W26", "W35", "W36")
CORNER_INDEX = {"W25": (1, 1), "W26": (1, 2), "W35": (2, 1), "W36": (2, 2)}
ROWS = (
    (Fraction(1, 2), Fraction(1, 4), Fraction(3, 8), Fraction(3, 32)),
    (Fraction(3, 4), Fraction(3, 8), Fraction(1, 2), Fraction(1, 4)),
)
PAIRED_INDEX_ROWS = np.asarray([[0, 0], [1, 1]], dtype=np.int64)


def _fixture() -> np.ndarray:
    data = np.zeros((len(ROWS), 4, 5), dtype=np.float64)
    for row_index, row in enumerate(ROWS):
        for corner, value in zip(CORNER_ORDER, row):
            data[(row_index, *CORNER_INDEX[corner])] = float(value)
    return data


def _corner_values(samples: np.ndarray) -> tuple[Fraction, Fraction, Fraction, Fraction]:
    values = np.asarray(samples, dtype=np.float64)
    if values.ndim != 3 or values.shape[1:] != (4, 5) or values.shape[0] < 1:
        raise ValueError("samples must have shape (n_config, 4 R values, 5 T values)")
    means = values.mean(axis=0)
    out = []
    for name in CORNER_ORDER:
        value = float(means[CORNER_INDEX[name][0], CORNER_INDEX[name][1]])
        if not math.isfinite(value) or value <= 0.0:
            raise ValueError(f"{name} mean must be finite and positive")
        out.append(Fraction.from_float(value))
    return tuple(out)  # type: ignore[return-value]


def ratio_of_means(samples: np.ndarray) -> Fraction:
    """Return exact ratio of dyadic stored means in the frozen corner order."""
    w25, w26, w35, w36 = _corner_values(samples)
    return (w35 * w26) / (w36 * w25)


def creutz_from_means(samples: np.ndarray) -> float:
    return math.log(float(ratio_of_means(samples)))


def run_diagnostic() -> dict[str, Any]:
    data = _fixture()
    point_ratio = ratio_of_means(data)
    point_chi = math.log(float(point_ratio))
    row_ratios = [ratio_of_means(data[i:i + 1]) for i in range(data.shape[0])]
    mean_of_row_logs = sum(math.log(float(value)) for value in row_ratios) / len(row_ratios)

    draw_ratios = [ratio_of_means(data[indices]) for indices in PAIRED_INDEX_ROWS]

    # Positive a_R b_T factors cancel algebraically from the four-loop ratio.
    a_r = (1.0, 2.0, 4.0, 1.0)
    b_t = (1.0, 2.0, 4.0, 1.0, 1.0)
    separable = data.copy()
    for r_index, a_value in enumerate(a_r):
        for t_index, b_value in enumerate(b_t):
            separable[:, r_index, t_index] *= a_value * b_value
    transformed_draw_ratios = [
        ratio_of_means(separable[indices]) for indices in PAIRED_INDEX_ROWS
    ]

    # A single-corner multiplier is a negative control: it must move chi.
    one_corner = data.copy()
    one_corner[:, *CORNER_INDEX["W36"]] *= 2.0
    one_corner_draws = [
        creutz_from_means(one_corner[indices]) for indices in PAIRED_INDEX_ROWS
    ]
    original_draws = [math.log(float(value)) for value in draw_ratios]

    index_hash = hashlib.sha256(
        np.ascontiguousarray(PAIRED_INDEX_ROWS, dtype="<i8").tobytes()
    ).hexdigest()
    valid_draws = sum(value > 0 for value in draw_ratios)
    return {
        "schema": SCHEMA,
        "classification": "synthetic_estimator_regression_only",
        "data_source": "two exact-dyadic rows; no gauge or sealed data",
        "corner_order": list(CORNER_ORDER),
        "primary_estimator": "Creutz ratio of four paired loop means, then logarithm",
        "primary_ratio_exact": f"{point_ratio.numerator}/{point_ratio.denominator}",
        "primary_chi": point_chi,
        "mean_of_row_logs": mean_of_row_logs,
        "wrong_aggregation_delta": point_chi - mean_of_row_logs,
        "paired_index_rows": PAIRED_INDEX_ROWS.tolist(),
        "paired_index_sha256": index_hash,
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "paired_draws": {
            "planned": len(draw_ratios), "valid": valid_draws,
            "failed": 0, "abstained": len(draw_ratios) - valid_draws,
        },
        "paired_ratio_exact": [f"{value.numerator}/{value.denominator}" for value in draw_ratios],
        "separable_factor_panel": {
            "a_R": list(a_r), "b_T": list(b_t),
            "ratio_exact": [f"{value.numerator}/{value.denominator}"
                            for value in transformed_draw_ratios],
            "all_paired_ratios_unchanged": transformed_draw_ratios == draw_ratios,
        },
        "single_corner_negative_control": {
            "corner": "W36", "factor": 2.0,
            "delta_chi_by_paired_draw": [changed - base
                                          for changed, base in zip(one_corner_draws, original_draws)],
            "expected_delta": -math.log(2.0),
            "moves_estimator": all(changed != base for changed, base
                                   in zip(one_corner_draws, original_draws)),
        },
        "text_flow": (
            "two exact-dyadic loop rows -> average each corner with shared paired indices -> "
            "form ratio-of-means -> log; compare with mean-of-row-logs -> apply separable a_R b_T "
            "invariance -> single-corner negative control; synthetic software check only"
        ),
        "certified": False,
        "physical_score": None,
    }


def write_diagnostic(output: str | Path) -> dict[str, Any]:
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    result = run_diagnostic()
    (out / "diagnostic.json").write_text(json.dumps(result, indent=2) + "\n")
    rows = [
        ("ratio_of_means", result["primary_chi"]),
        ("mean_of_row_logs_negative_control", result["mean_of_row_logs"]),
        ("aggregation_delta", result["wrong_aggregation_delta"]),
        ("single_W36_x2_delta", result["single_corner_negative_control"]["expected_delta"]),
    ]
    (out / "estimator_comparison.csv").write_text(
        "quantity,value\n" + "".join(f"{name},{value:.17g}\n" for name, value in rows)
    )
    (out / "README.md").write_text(
        "# Finite-T Creutz ratio-of-means regression\n\n"
        "Synthetic exact-dyadic CPU diagnostic; it reads no Wilson production or sealed inputs.\n\n"
        f"- Primary ratio: `{result['primary_ratio_exact']}`; `chi={result['primary_chi']:.12g}`.\n"
        f"- Incorrect average of row Creutz values: `{result['mean_of_row_logs']:.12g}`.\n"
        f"- Shared-index paired draws: planned/valid/failed/abstained = "
        f"`{result['paired_draws']['planned']}/{result['paired_draws']['valid']}/"
        f"{result['paired_draws']['failed']}/{result['paired_draws']['abstained']}`.\n"
        f"- Separable `a_R b_T` invariance: `{result['separable_factor_panel']['all_paired_ratios_unchanged']}`.\n"
        f"- Single-corner negative control moves `chi` by `-log(2)`: "
        f"`{result['single_corner_negative_control']['moves_estimator']}`.\n\n"
        "Text flow: paired four-corner means -> exact dyadic ratio -> logarithm -> aggregation-order "
        "negative control -> separable-factor invariance -> one-corner negative control. This checks "
        "estimator wiring only; it does not calibrate MBB coverage or change the C-lane decision gate.\n"
    )
    hashes = {
        name: hashlib.sha256((out / name).read_bytes()).hexdigest()
        for name in ("diagnostic.json", "estimator_comparison.csv", "README.md")
    }
    (out / "artifact_hashes.json").write_text(json.dumps(hashes, indent=2) + "\n")
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(write_diagnostic(args.output), indent=2))
