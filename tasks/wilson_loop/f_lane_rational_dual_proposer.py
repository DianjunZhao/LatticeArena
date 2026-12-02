"""Finite exact-rational dictionary proposer for Wilson F dual certificates.

This deliberately small search is a candidate generator, not an SDP solver.
It proposes PSD matrices assembled from rank-one rational Gram matrices and
dyadic relative scales, then sends every candidate to the independent exact
reader.  Search exhaustion without a certificate leaves the full region
unresolved; it never implies feasibility.
"""
from __future__ import annotations

from fractions import Fraction
from math import gcd
from typing import Any

from .f_lane_rational_dual_certificate import verify_rational_dual_exclusion


SCHEMA = "wilson-f-rational-dual-dictionary-proposer-v1"
_DIRECTIONS = (
    (1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (1, -2),
    (2, 1), (2, -1), (1, 3), (1, -3), (3, 1), (3, -1),
    (1, 4), (1, -4), (4, 1), (4, -1),
)
_RELATIVE_SCALES = tuple(Fraction(2) ** power for power in (-6, -4, -2, -1, 0, 1, 2, 4, 6))
_ZERO = ((Fraction(0), Fraction(0)), (Fraction(0), Fraction(0)))


def _rank_one(vector: tuple[int, int]):
    a, b = vector
    return ((Fraction(a * a), Fraction(a * b)),
            (Fraction(a * b), Fraction(b * b)))


def _positive_dictionary():
    matrices = []
    seen = set()
    for vector in _DIRECTIONS:
        divisor = gcd(abs(vector[0]), abs(vector[1])) or 1
        primitive = (vector[0] // divisor, vector[1] // divisor)
        if primitive[0] < 0 or (primitive[0] == 0 and primitive[1] < 0):
            primitive = (-primitive[0], -primitive[1])
        matrix = _rank_one(primitive)
        signature = (matrix[0][0], matrix[0][1], matrix[1][1])
        if signature not in seen:
            seen.add(signature)
            matrices.append(matrix)
    identity = ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)))
    matrices.append(identity)
    return tuple(matrices)


def _scaled(matrix, scale: Fraction):
    return tuple(tuple(scale * item for item in row) for row in matrix)


def _json_matrix(matrix):
    return [[str(item) for item in row] for row in matrix]


def _candidate_pairs():
    positive = _positive_dictionary()
    # The zero/zero pair is a vacuous witness with identically zero pairing.
    # Excluding it makes every reported "best" candidate informative.
    pairs = []
    pairs.extend((matrix, _ZERO) for matrix in positive)
    pairs.extend((_ZERO, matrix) for matrix in positive)
    for z_b in positive:
        for z_c in positive:
            for scale in _RELATIVE_SCALES:
                pairs.append((z_b, _scaled(z_c, scale)))
    return tuple(pairs)


def propose_rational_dual_exclusion(
    moment_box: object,
    *,
    x_interval: object,
    q_upper_at_t5: object,
    max_candidates: int | None = None,
) -> dict[str, Any]:
    """Search a finite rational PSD dictionary and exact-verify every witness.

    A returned exclusion is only as strong as the supplied rational outer box
    and q bound.  The finite search dictionary is incomplete by design: no
    certificate means ``UNRESOLVED_REGION_RETAINED``, never feasibility.
    """
    pairs = _candidate_pairs()
    if (max_candidates is not None
            and (isinstance(max_candidates, bool) or not isinstance(max_candidates, int)
                 or max_candidates < 1)):
        planned = len(pairs)
        return {
            "schema": SCHEMA,
            "status": "ABSTAIN_PROPOSER_BUDGET",
            "certified_exclusion": False,
            "candidate_denominator": {
                "planned": planned, "valid": 0, "failed": 0, "abstained": planned,
                "evaluated": 0, "early_certificate_stop": 0, "budget_stop": 0,
                "unvisited_due_to_invalid_request": planned,
            },
            "input_rejected": True,
            "reasons": ["max_candidates must be a positive integer or None"],
            "mathematical_exclusion_verified": False,
            "certified": False,
            "physical_score": None,
        }

    planned = len(pairs)
    budget = planned if max_candidates is None else min(planned, max_candidates)
    best_result = None
    best_pair = None
    valid = 0
    failed = 0
    evaluated = 0
    for z_b, z_c in pairs[:budget]:
        result = verify_rational_dual_exclusion(
            moment_box,
            x_interval=x_interval,
            q_upper_at_t5=q_upper_at_t5,
            z_b=_json_matrix(z_b),
            z_c=_json_matrix(z_c),
        )
        evaluated += 1
        if result["status"] == "ABSTAIN_DUAL_CERTIFICATE_INPUT":
            failed += 1
            continue
        valid += 1
        value = Fraction(result["max_pairing_upper_exact"])
        if best_result is None or value < Fraction(best_result["max_pairing_upper_exact"]):
            best_result = result
            best_pair = (z_b, z_c)
        if result["certified_exclusion"]:
            early_stop = budget - evaluated
            budget_stop = planned - budget
            return {
                "schema": SCHEMA,
                "status": "CERTIFIED_EXCLUSION",
                "certified_exclusion": True,
                "dictionary_id": "rank1_integer_gram_plus_identity_relative_dyadics_v1",
                "certificate": {
                    "z_b": _json_matrix(z_b),
                    "z_c": _json_matrix(z_c),
                    "max_pairing_upper_exact": result["max_pairing_upper_exact"],
                    "reader_status": result["status"],
                    "reader_denominators": result["denominators"],
                },
                "candidate_denominator": {
                    "planned": planned, "valid": valid, "failed": failed,
                    "abstained": planned - evaluated,
                    "evaluated": evaluated,
                    "early_certificate_stop": early_stop,
                    "budget_stop": budget_stop,
                },
                "text_flow": (
                    "rational outer box -> finite PSD Gram dictionary -> exact reader checks each proposed pair -> "
                    "first strict-negative pairing excludes this supplied box"
                ),
                "mathematical_exclusion_verified": True,
                "physical_evidence_certified": False,
                "certified": False,
                "physical_score": None,
            }

    if best_result is None:
        status = "ABSTAIN_PROPOSER_INPUT"
        best_payload = None
        best_matrix_payload = None
    else:
        status = "UNRESOLVED_REGION_RETAINED"
        best_payload = best_result["max_pairing_upper_exact"]
        best_matrix_payload = {
            "z_b": _json_matrix(best_pair[0]),
            "z_c": _json_matrix(best_pair[1]),
        }
    early_stop = 0
    budget_stop = planned - budget if budget < planned else 0
    input_rejected = best_result is None
    return {
        "schema": SCHEMA,
        "status": status,
        "certified_exclusion": False,
        "dictionary_id": "rank1_integer_gram_plus_identity_relative_dyadics_v1",
        "best_nonexcluding_candidate": best_matrix_payload,
        "best_max_pairing_upper_exact": best_payload,
        "candidate_denominator": {
            "planned": planned, "valid": valid, "failed": failed,
            "abstained": planned - evaluated,
            "evaluated": evaluated,
            "early_certificate_stop": early_stop,
            "budget_stop": budget_stop,
        },
        "input_rejected": input_rejected,
        "mathematical_exclusion_verified": False,
        "interpretation": (
            "no strict-negative witness was found in the finite dictionary; this is not a feasibility proof"
        ),
        "text_flow": (
            "rational outer box -> finite PSD Gram dictionary -> exact reader checks candidates -> "
            "strict negative certifies exclusion; no certificate or budget stop retains the full region"
        ),
        "certified": False,
        "physical_score": None,
    }
