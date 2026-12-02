"""Exact rational verifier for a sufficient F-lane Hausdorff exclusion witness.

This is a math-only helper. It can certify that a proposed PSD dual pairing is
strictly negative over one rational moment/node box, but it cannot construct a
witness, certify input intervals from Wilson data, or promote an F-lane result.
"""
from __future__ import annotations

import csv
import hashlib
import json
from fractions import Fraction
from itertools import product
from pathlib import Path
from typing import Any


SCHEMA = "wilson-f-rational-hausdorff-dual-v1"


def _fraction(value: object, name: str) -> Fraction:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be an exact rational, not bool")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, str):
        try:
            return Fraction(value)
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError(f"{name} must be a finite rational string") from exc
    raise ValueError(f"{name} must be an integer or rational string; floats are not accepted")


def _matrix(value: object, name: str) -> tuple[Fraction, Fraction, Fraction]:
    if not isinstance(value, (list, tuple)) or len(value) != 2:
        raise ValueError(f"{name} must be a 2x2 matrix")
    rows = []
    for row_index, row in enumerate(value):
        if not isinstance(row, (list, tuple)) or len(row) != 2:
            raise ValueError(f"{name} must be a 2x2 matrix")
        rows.append(tuple(_fraction(item, f"{name}[{row_index}]") for item in row))
    if rows[0][1] != rows[1][0]:
        raise ValueError(f"{name} must be symmetric")
    z00, z01, z11 = rows[0][0], rows[0][1], rows[1][1]
    if z00 < 0 or z11 < 0 or z00 * z11 - z01 * z01 < 0:
        raise ValueError(f"{name} must be positive semidefinite")
    return z00, z01, z11


def _box_vertices(moment_box: object) -> tuple[tuple[Fraction, Fraction, Fraction], ...]:
    if not isinstance(moment_box, (list, tuple)) or len(moment_box) != 3:
        raise ValueError("moment_box must contain intervals for m1, m2, and m3")
    intervals = []
    for index, pair in enumerate(moment_box, start=1):
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValueError("each moment interval must have exact lower and upper endpoints")
        lo = _fraction(pair[0], f"m{index}.lower")
        hi = _fraction(pair[1], f"m{index}.upper")
        if lo < 0 or hi > 1 or lo > hi:
            raise ValueError("normalized moment intervals must satisfy 0 <= lower <= upper <= 1")
        intervals.append((lo, hi))
    return tuple(product(*intervals))


def _quadratic_max(a: Fraction, b: Fraction, c: Fraction,
                   lo: Fraction, hi: Fraction) -> Fraction:
    values = [a * lo * lo + b * lo + c, a * hi * hi + b * hi + c]
    if a < 0:
        stationary = -b / (2 * a)
        if lo < stationary < hi:
            values.append(a * stationary * stationary + b * stationary + c)
    return max(values)


def verify_rational_dual_exclusion(
    moment_box: object,
    *,
    x_interval: object,
    q_upper_at_t5: object,
    z_b: object,
    z_c: object,
) -> dict[str, Any]:
    """Verify a strict negative dual pairing over the whole rational box.

    For each moment vertex, ``<Z_B, B_min> + <Z_C, x*A-B>`` is a quadratic in
    x. The expression is affine in each moment coordinate, so maximizing over
    all eight box vertices and the exact quadratic extrema covers the complete
    moment/node rectangle. A certificate is accepted only when both dual
    matrices are symmetric PSD and the exact maximum is strictly negative.
    """
    try:
        if not isinstance(x_interval, (list, tuple)) or len(x_interval) != 2:
            raise ValueError("x_interval must contain exact lower and upper endpoints")
        x_lo = _fraction(x_interval[0], "x_interval.lower")
        x_hi = _fraction(x_interval[1], "x_interval.upper")
        if x_lo <= 0 or x_hi > 1 or x_lo > x_hi:
            raise ValueError("node interval must satisfy 0 < lower <= upper <= 1")
        q = _fraction(q_upper_at_t5, "q_upper_at_t5")
        if q < 0:
            raise ValueError("q_upper_at_t5 must be nonnegative")
        z_b00, z_b01, z_b11 = _matrix(z_b, "Z_B")
        z_c00, z_c01, z_c11 = _matrix(z_c, "Z_C")
        vertices = _box_vertices(moment_box)
    except ValueError as exc:
        return {
            "schema": SCHEMA,
            "status": "ABSTAIN_DUAL_CERTIFICATE_INPUT",
            "certified_exclusion": False,
            "max_pairing_upper_exact": None,
            "reasons": [str(exc)],
            "denominators": {"planned": 1, "valid": 0, "failed": 1, "abstained": 0},
            "certified": False,
            "physical_score": None,
        }

    inverse_one_plus_q = Fraction(1, 1) / (1 + q)
    candidates = []
    for m1, m2, m3 in vertices:
        # Pairing coefficients for B_min = B(m)-m1/(1+q) vv^T,
        # C = x*A(m)-B(m), v=(1,x).
        a = -z_b11 * m1 * inverse_one_plus_q
        b = (-2 * z_b01 * m1 * inverse_one_plus_q
             + z_c00 + 2 * z_c01 * m1 + z_c11 * m2)
        c = (z_b00 * m1 * q * inverse_one_plus_q
             + 2 * z_b01 * m2 + z_b11 * m3
             - z_c00 * m1 - 2 * z_c01 * m2 - z_c11 * m3)
        candidates.append(_quadratic_max(a, b, c, x_lo, x_hi))

    maximum = max(candidates)
    excluded = maximum < 0
    return {
        "schema": SCHEMA,
        "status": "CERTIFIED_EXCLUSION" if excluded else "UNRESOLVED_REGION_RETAINED",
        "certified_exclusion": excluded,
        "max_pairing_upper_exact": f"{maximum.numerator}/{maximum.denominator}",
        "moment_box_vertices_checked": len(vertices),
        "x_quadratic_extrema_checked": len(candidates),
        "strict_negative_required": True,
        "text_flow": (
            "rational moment/node box -> verify symmetric PSD Z_B,Z_C -> enumerate all moment-box vertices "
            "-> exact quadratic maximum over x including stationary point -> strict negative excludes; "
            "otherwise retain region as unresolved"
        ),
        "denominators": {
            "planned": 1, "valid": int(excluded), "failed": 0,
            "abstained": int(not excluded),
        },
        "certified": False,
        "physical_score": None,
    }


def run_diagnostic() -> dict[str, Any]:
    impossible_box = verify_rational_dual_exclusion(
        [["1/2", "3/5"], ["1/10", "1/5"], ["0", "1/10"]],
        x_interval=["1/10", "1/5"], q_upper_at_t5="1",
        z_b=[["0", "0"], ["0", "0"]],
        z_c=[["1", "0"], ["0", "0"]],
    )
    positive_node = verify_rational_dual_exclusion(
        [["1/5", "1/5"], ["1/25", "1/25"], ["1/125", "1/125"]],
        x_interval=["1/5", "1/5"], q_upper_at_t5="1/2",
        z_b=[["1", "0"], ["0", "1"]],
        z_c=[["0", "0"], ["0", "0"]],
    )
    interior_stationary = verify_rational_dual_exclusion(
        [["1", "1"], ["1", "1"], ["1", "1"]],
        x_interval=["1/4", "3/4"], q_upper_at_t5="0",
        z_b=[["0", "0"], ["0", "1"]],
        z_c=[["1", "0"], ["0", "0"]],
    )
    invalid_witness = verify_rational_dual_exclusion(
        [["1/2", "3/5"], ["1/10", "1/5"], ["0", "1/10"]],
        x_interval=["1/10", "1/5"], q_upper_at_t5="1",
        z_b=[["0", "0"], ["0", "0"]],
        z_c=[["-1", "0"], ["0", "0"]],
    )
    cases = {
        "known_incompatible_box": impossible_box,
        "positive_ground_node_not_excluded": positive_node,
        "interior_stationary_point": interior_stationary,
        "non_psd_negative_control": invalid_witness,
    }
    accepted = sum(result["status"] != "ABSTAIN_DUAL_CERTIFICATE_INPUT"
                   for result in cases.values())
    exclusions = sum(result["certified_exclusion"] for result in cases.values())
    unresolved = sum(result["status"] == "UNRESOLVED_REGION_RETAINED"
                     for result in cases.values())
    return {
        "schema": SCHEMA,
        "classification": "synthetic_exact_rational_certificate_regression",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "cases": cases,
        "scenario_denominators": {
            "unit": "synthetic rational certificate scenario",
            "planned": len(cases), "valid": accepted,
            "failed": 0, "abstained": len(cases) - accepted,
        },
        "certified_exclusions": exclusions,
        "unresolved_regions_retained": unresolved,
        "physical_score": None,
        "text_flow": (
            "rational moment/node box -> exact PSD check for Z_B,Z_C -> all moment vertices plus exact "
            "quadratic extrema -> strict negative upper pairing excludes one synthetic region; "
            "otherwise retain region; malformed PSD witness abstains"
        ),
    }


def write_diagnostic(output: str | Path) -> dict[str, Any]:
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    result = run_diagnostic()
    (out / "diagnostic.json").write_text(json.dumps(result, indent=2) + "\n")
    with (out / "certificate_cases.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["case", "status", "exact_max_pairing_upper", "certified_exclusion"])
        for name, case in result["cases"].items():
            writer.writerow([name, case["status"], case["max_pairing_upper_exact"],
                             str(case["certified_exclusion"]).lower()])
    impossible = result["cases"]["known_incompatible_box"]
    positive = result["cases"]["positive_ground_node_not_excluded"]
    stationary = result["cases"]["interior_stationary_point"]
    invalid = result["cases"]["non_psd_negative_control"]
    (out / "README.md").write_text(
        "# F-lane rational dual-certificate regression\n\n"
        "Synthetic exact-rational CPU checks for a sufficient exclusion witness. The checker verifies "
        "symmetric PSD dual matrices and the exact maximum over a rational moment/node box; it does not "
        "construct a witness or read Wilson-loop measurements.\n\n"
        f"- Incompatible box: exact maximum `{impossible['max_pairing_upper_exact']}` -> "
        f"`{impossible['status']}`.\n"
        f"- Positive ground-node fixture: exact maximum `{positive['max_pairing_upper_exact']}` -> "
        f"`{positive['status']}`; it is retained.\n"
        f"- Interior stationary-point fixture: exact maximum `{stationary['max_pairing_upper_exact']}`.\n"
        f"- Indefinite dual negative control: `{invalid['status']}`.\n"
        f"- Scenario denominator planned/valid/failed/abstained = "
        f"`{result['scenario_denominators']['planned']}/{result['scenario_denominators']['valid']}/"
        f"{result['scenario_denominators']['failed']}/{result['scenario_denominators']['abstained']}`.\n\n"
        "Text flow: `joint C4..C7 moment box -> rational Z_B,Z_C -> exact PSD validation -> enumerate "
        "all eight moment vertices and each x-quadratic maximum -> strict negative upper bound certifies "
        "exclusion; any nonnegative maximum leaves the region unresolved; malformed witness abstains`.\n\n"
        "This only verifies the algebraic certificate checker. It does not prove the measured moment box, "
        "q upper bound, common coverage, omitted-state envelope, Nt16/Nt32 matching, or F-lane force error "
        "budget. F remains `GROUND_STATE_FORCE_UNCERTIFIED`, `physical_score=null`.\n"
    )
    hashes = {
        name: hashlib.sha256((out / name).read_bytes()).hexdigest()
        for name in ("diagnostic.json", "certificate_cases.csv", "README.md")
    }
    (out / "artifact_hashes.json").write_text(json.dumps(hashes, indent=2) + "\n")
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(write_diagnostic(args.output), indent=2))
