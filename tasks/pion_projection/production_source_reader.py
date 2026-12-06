"""Read the open Pion E/anchor package and its statistical claims in one snapshot.

This is an intake, not a release gate. An accepted row records which source
claims were replayed. It confers no authority on their issuer or theorems.
"""
from __future__ import annotations

import json
from fractions import Fraction
from hashlib import sha256
from math import ceil
from io import BytesIO
from zipfile import BadZipFile

import numpy as np

from core.npz_safety import validate_npz_payload
from core.source_integrity import SourceByteSnapshot, verify_source_snapshot
from .anchor_scalar_reader import (
    IMPLEMENTATION_SHA256 as ANCHOR_SCALAR_IMPLEMENTATION_SHA256,
    MAP_HASH as ANCHOR_SCALAR_MAP_HASH,
    MAP_ID as ANCHOR_SCALAR_MAP_ID,
    SCALAR_MAP_ROUNDING_ABS_UPPER,
)
from .anchor_scalar_reader import _strict_json, anchor_scalar
from .bounded_block_risk_anchor_vector import markov_anchor_mean_box
from .bounded_block_risk_contract import selected_protocol
from .per_block_tv_source_reader import read_per_block_tv_bounds

E_MEMBER_TABLE_SCHEMA = "pion-e-reference-anchor-member-table-v1"
SCALAR_MAP_DOMAIN_SCHEMA = "pion-scalar-map-domain-receipt-v1"
SURROGATE_TARGET_PROOF_SCHEMA = "pion-surrogate-target-bridge-proof-v2"


def _digest(snapshot, role):
    payload = snapshot.read_bytes(role)
    if not payload:
        raise ValueError(f"{role}: empty source file")
    value = sha256(payload).hexdigest()
    if value != snapshot.expected_hashes.get(role):
        raise ValueError(f"{role}: captured digest mismatch")
    return value


def _exact(value):
    # Requiring a string avoids parsing a near-threshold input through binary64.
    if not isinstance(value, str):
        raise ValueError("statistical endpoints must be exact numeric strings")
    return Fraction(value)


def _canonical_sha256(value):
    return sha256(json.dumps(
        value, sort_keys=True, separators=(",", ":"), allow_nan=False,
    ).encode("utf-8")).hexdigest()


def _read_scalar_map_domain(snapshot, plan, root, scalar_map_sha256):
    receipt = _strict_json(snapshot, "scalar_map_domain_receipt")
    expected_fields = {
        "schema", "e_root_sha256", "target_law_id", "scalar_map_id",
        "scalar_map_sha256", "domain_claim", "invalid_state_mass_upper_exact",
        "support_exact", "domain_proof_sha256",
    }
    proof = snapshot.read_bytes("scalar_map_domain_proof")
    proof_sha256 = sha256(proof).hexdigest()
    if (set(receipt) != expected_fields
            or receipt.get("schema") != SCALAR_MAP_DOMAIN_SCHEMA
            or receipt.get("e_root_sha256") != root
            or receipt.get("target_law_id") != plan.get("target_law_id")
            or receipt.get("scalar_map_id") != ANCHOR_SCALAR_MAP_ID
            or receipt.get("scalar_map_sha256") != scalar_map_sha256
            or receipt.get("domain_claim") != "pi_almost_sure_defined"
            or receipt.get("invalid_state_mass_upper_exact") != "0"
            or receipt.get("support_exact") != ["1/10", "3"]
            or receipt.get("domain_proof_sha256") != proof_sha256
            or not proof):
        raise ValueError(
            "surrogate map-domain receipt must bind the target law, frozen map, full support and proof bytes"
        )
    return {
        "schema": SCALAR_MAP_DOMAIN_SCHEMA,
        "receipt_sha256": _digest(snapshot, "scalar_map_domain_receipt"),
        "proof_sha256": proof_sha256,
        "domain_claim": receipt["domain_claim"],
        "invalid_state_mass_upper_exact": receipt["invalid_state_mass_upper_exact"],
        "support_exact": list(receipt["support_exact"]),
        "source_claim_authenticated": False,
    }


def _read_target_proof(snapshot, target, plan, root):
    proof = _strict_json(snapshot, "target_proof")
    surrogate = target["route"] == "surrogate_signed_difference"
    bindings = {
        "schema": (SURROGATE_TARGET_PROOF_SCHEMA if surrogate
                   else "pion-direct-target-projection-proof-v1"),
        "quantity": "E_pi[ideal_acosh(r)]-m_star" if surrogate else "m_star",
        "e_root_sha256": root,
        "target_law_id": plan["target_law_id"],
        "anchor_coverage_sha256": target["anchor_coverage_sha256"],
        "branch_intervals_sha256": _canonical_sha256(target["branch_intervals"]),
        "math_proof_sha256": _digest(snapshot, "target_math_proof"),
    }
    if surrogate:
        bindings.update(
            scalar_map_sha256=target["scalar_map_sha256"],
            scalar_map_domain_receipt_sha256=target["scalar_map_domain_receipt_sha256"],
            bound_over_R_exact=target["bound_over_R"],
        )
    if (set(proof) != set(bindings) | {"common_event_id", "projection_miss_upper"}
            or any(proof[field] != expected for field, expected in bindings.items())
            or not isinstance(proof["common_event_id"], str)
            or not proof["common_event_id"].strip()):
        raise ValueError("target proof does not bind the same branches, law, anchor coverage and proof bytes")
    if not 0 <= _exact(proof["projection_miss_upper"]) <= _exact(target["projection_miss_upper"]):
        raise ValueError("target projection miss understates the proof's bound")
    return {**bindings, "common_event_id": proof["common_event_id"],
            "projection_miss_upper": proof["projection_miss_upper"],
            "proof_sha256": _digest(snapshot, "target_proof"),
            "source_claim_authenticated": False}


def _ordered(values):
    return (isinstance(values, list) and bool(values)
            and all(type(item) is int and item >= 0 for item in values)
            and all(a < b for a, b in zip(values, values[1:])))


def _float_outward(value: Fraction, *, lower: bool) -> float:
    result = float(value)
    represented = Fraction.from_float(result)
    if lower and represented > value:
        result = float(np.nextafter(result, -np.inf))
    elif not lower and represented < value:
        result = float(np.nextafter(result, np.inf))
    return result


def _slice_receipt(array, *, array_key, row_index, axes):
    index = tuple(row_index) if isinstance(row_index, list) else row_index
    sliced = np.asarray(array[index])
    metadata = {
        "array_key": array_key,
        "row_index": row_index,
        "axes": list(axes),
        "dtype": sliced.dtype.str,
        "shape": list(sliced.shape),
    }
    digest = sha256(
        json.dumps(metadata, sort_keys=True, separators=(",", ":")).encode()
        + b"\0" + np.ascontiguousarray(sliced).tobytes(order="C")
    ).hexdigest()
    return {**metadata, "slice_sha256": digest}


def _e_member_table(plan, source_sha256, configuration_ids, trajectory_ids, pp, a4p):
    """Rebuild the exact decoded row map for shared E/reference/anchor arrays."""
    pp_order = plan["pp_order"]
    expected_channels = pp_order + ["local_A4P"]
    if plan["channels"] != expected_channels:
        raise ValueError("member table channels must be PP basis followed by local A4P")
    rows = []
    for row_index, (configuration_id, trajectory_id) in enumerate(
        zip(configuration_ids, trajectory_ids)
    ):
        reference = {
            observable: _slice_receipt(
                pp, array_key="pp", row_index=[row_index, channel_index], axes=["time"],
            )
            for channel_index, observable in enumerate(pp_order)
        }
        reference["local_A4P"] = _slice_receipt(
            a4p, array_key="a4p", row_index=row_index, axes=["time"],
        )
        rows.append({
            "configuration_id": int(configuration_id),
            "trajectory_id": int(trajectory_id),
            "reference_chain_id": plan["anchor_chain_id"],
            "anchor_chain_id": plan["anchor_chain_id"],
            "reference": reference,
            "anchor": {"PP_n0": reference["PP_n0"]},
        })
    return {
        "schema": E_MEMBER_TABLE_SCHEMA,
        "source_role": "e_correlators",
        "source_sha256": source_sha256,
        "array_contract": {
            "pp": {"axes": ["configuration", "channel", "time"],
                   "dtype": pp.dtype.str, "shape": list(pp.shape)},
            "a4p": {"axes": ["configuration", "time"],
                    "dtype": a4p.dtype.str, "shape": list(a4p.shape)},
        },
        "entries": rows,
    }


def _read_e_rows(snapshot, plan, n_anchor, member_table, source_sha256):
    payload = snapshot.read_bytes("e_correlators")
    validate_npz_payload(payload, max_uncompressed_bytes=64 * 1024 * 1024)
    with np.load(BytesIO(payload), allow_pickle=False) as arrays:
        if set(arrays.files) != {"schema", "configuration_ids", "trajectory_ids", "pp", "a4p"}:
            raise ValueError("E member axes require configuration_ids, trajectory_ids, pp, a4p")
        schema = arrays["schema"]
        if schema.shape != () or schema.dtype.kind != "U" or schema.item() != "optimize-d04-raw-correlators-v1":
            raise ValueError("unsupported E correlator archive schema")
        for key in ("configuration_ids", "trajectory_ids"):
            ids = arrays[key]
            if (ids.dtype.kind not in "iu" or ids.shape != (n_anchor,)
                    or (ids.dtype.kind == "u" and np.any(ids > np.iinfo(np.int64).max))
                    or not _ordered(plan.get(key)) or ids.tolist() != plan[key]):
                raise ValueError(f"E {key} differ from the frozen whole-row plan")
        for key, shape in (("pp", (n_anchor, 3, 16)), ("a4p", (n_anchor, 16))):
            array = arrays[key]
            if (array.shape != shape or array.dtype.kind != "f"
                    or array.dtype.itemsize not in (2, 4, 8)
                    or not np.isfinite(array).all()):
                raise ValueError(
                    f"E {key} must have finite float16/32/64 entries and shape {shape}; "
                    "widening to binary64 must be exact"
                )
        expected_member_table = _e_member_table(
            plan, source_sha256, arrays["configuration_ids"], arrays["trajectory_ids"],
            arrays["pp"], arrays["a4p"],
        )
        if member_table != expected_member_table:
            raise ValueError(
                "E/reference/anchor row member table differs from captured decoded arrays"
            )
        return np.asarray(arrays["pp"], dtype=np.float64).copy()


def read_pion_score_prediction_table(
    snapshot, *, expected_e_root_sha256, expected_run_spec_sha256,
    expected_score_map_sha256, expected_candidate_artifact_sha256,
    expected_ordered_block_ids,
):
    """Read the source-bound 4000 x F score outcomes table.

    Status labels and source hashes are structurally checked only. In
    particular, ``authenticated_failure`` remains a producer/reviewer claim;
    the reader does not authenticate its issuer or failure evidence.
    """
    result = {
        "status": "ABSTAIN_PION_SCORE_TABLE",
        "failure_authority_authenticated": False,
        "certified": False,
        "physical_score": None,
    }
    if not isinstance(snapshot, SourceByteSnapshot):
        return {**result, "reason": "score table requires a captured SourceByteSnapshot"}
    if "score_predictions" not in snapshot.expected_hashes:
        return {**result, "reason": "score_predictions role is not pinned in the source snapshot"}
    try:
        raw = snapshot.read_bytes("score_predictions")
        digest = sha256(raw).hexdigest()
        if digest != snapshot.expected_hashes["score_predictions"]:
            raise ValueError("score_predictions captured digest mismatch")
        validate_npz_payload(raw, max_uncompressed_bytes=64 * 1024 * 1024)
        protocol = selected_protocol()
        comparison_ids = protocol["comparison_family"]["ids"]
        domain_lower, domain_upper = protocol["score"]["prediction_domain"]
        planned_ids = list(expected_ordered_block_ids)
        if (not planned_ids or not all(isinstance(item, str) and item.strip()
                                       for item in planned_ids)
                or len(planned_ids) != len(set(planned_ids))):
            raise ValueError("expected ordered score block IDs are invalid")
        with np.load(BytesIO(raw), allow_pickle=False) as arrays:
            required = {
                "schema", "e_root_sha256", "run_spec_sha256", "score_map_sha256",
                "candidate_artifact_sha256",
                "block_ids", "comparison_ids", "reference_values",
                "candidate_values", "outcomes",
            }
            if set(arrays.files) != required:
                raise ValueError("score prediction archive has unknown or missing members")

            def scalar_text(name):
                value = arrays[name]
                if value.shape != () or value.dtype.kind != "U":
                    raise ValueError(f"score prediction {name} must be a Unicode scalar")
                return str(value.item())

            if scalar_text("schema") != "pion-production-score-table-v1":
                raise ValueError("unsupported score prediction archive schema")
            if (scalar_text("e_root_sha256") != expected_e_root_sha256
                    or scalar_text("run_spec_sha256") != expected_run_spec_sha256
                    or scalar_text("score_map_sha256") != expected_score_map_sha256):
                raise ValueError("score prediction table is not bound to E-root, RunSpec and score map")
            candidate_digest = scalar_text("candidate_artifact_sha256")
            if (len(expected_candidate_artifact_sha256) != 64
                    or any(char not in "0123456789abcdef"
                           for char in expected_candidate_artifact_sha256)
                    or candidate_digest != expected_candidate_artifact_sha256):
                raise ValueError(
                    "score prediction table is not bound to the validated operator artifact"
                )
            block_ids = arrays["block_ids"]
            comparisons = arrays["comparison_ids"]
            if (block_ids.dtype.kind != "U" or block_ids.shape != (len(planned_ids),)
                    or block_ids.tolist() != planned_ids):
                raise ValueError("score prediction block IDs differ from the frozen ordered plan")
            if (comparisons.dtype.kind != "U" or comparisons.shape != (len(comparison_ids),)
                    or comparisons.tolist() != comparison_ids):
                raise ValueError("score prediction comparison IDs differ from the frozen F=3 order")
            expected_shape = (len(planned_ids), len(comparison_ids))
            reference = arrays["reference_values"]
            candidate = arrays["candidate_values"]
            outcomes = arrays["outcomes"]
            if (reference.dtype != np.dtype("float64")
                    or candidate.dtype != np.dtype("float64")
                    or reference.shape != expected_shape or candidate.shape != expected_shape):
                raise ValueError("score prediction values must be float64 arrays with shape (planned, F)")
            if outcomes.dtype.kind != "U" or outcomes.shape != expected_shape:
                raise ValueError("score outcomes must be a Unicode array with shape (planned, F)")
            allowed = {"success", "authenticated_failure", "unresolved"}
            if not set(outcomes.reshape(-1).tolist()) <= allowed:
                raise ValueError("score table contains an unknown outcome status")
            valid = outcomes == "success"
            failures = outcomes == "authenticated_failure"
            unresolved = outcomes == "unresolved"
            if (not np.isfinite(reference[valid]).all()
                    or not np.isfinite(candidate[valid]).all()
                    or np.any(reference[valid] < domain_lower)
                    or np.any(reference[valid] > domain_upper)
                    or np.any(candidate[valid] < domain_lower)
                    or np.any(candidate[valid] > domain_upper)):
                raise ValueError("successful score predictions must be finite and inside the frozen domain")
            # The three columns compare one candidate against three fixed
            # references. A block may have fewer than three successful
            # comparisons, but every successful cell must still use the same
            # candidate prediction for that block.
            for row in range(len(planned_ids)):
                candidate_cells = candidate[row, valid[row]]
                if candidate_cells.size > 1 and np.any(candidate_cells != candidate_cells[0]):
                    raise ValueError(
                        f"score block {planned_ids[row]!r} uses inconsistent candidate predictions across comparisons"
                    )
            if (not np.isnan(reference[~valid]).all()
                    or not np.isnan(candidate[~valid]).all()):
                raise ValueError("failure/unresolved rows must not carry prediction values")
            counts = {
                comparison_ids[index]: {
                    "planned": len(planned_ids),
                    "valid": int(valid[:, index].sum()),
                    "failed": int(failures[:, index].sum()),
                    "unresolved": int(unresolved[:, index].sum()),
                }
                for index in range(len(comparison_ids))
            }
            if np.any(unresolved):
                return {
                    **result,
                    "status": "ABSTAIN_PION_SCORE_TABLE_UNRESOLVED",
                    "reason": "unresolved score rows remain in the full planned denominator",
                    "source_sha256": digest,
                    "comparison_denominators": counts,
                    "comparison_ids": list(comparison_ids),
                    "block_ids": planned_ids,
                }
            return {
                **result,
                "status": "STRUCTURALLY_REPLAYED_NOT_AUTHENTICATED",
                "source_sha256": digest,
                "e_root_sha256": expected_e_root_sha256,
                "run_spec_sha256": expected_run_spec_sha256,
                "score_map_sha256": expected_score_map_sha256,
                "candidate_artifact_sha256": expected_candidate_artifact_sha256,
                "comparison_ids": list(comparison_ids),
                "block_ids": planned_ids,
                "reference_values": reference.copy(),
                "candidate_values": candidate.copy(),
                "valid_blocks": valid.copy(),
                "failure_blocks": failures.copy(),
                "comparison_denominators": counts,
            }
    except (ValueError, TypeError, KeyError, OSError, BadZipFile, EOFError) as exc:
        return {**result, "reason": str(exc)}


def _contraction_power_upper(epsilon, exponent):
    """Round each product upwards on the binary64 subnormal grid, including 0**0=1."""
    scale = 1 << 1074
    base = ceil((1 - epsilon) * scale)
    result = scale
    while exponent:
        if exponent & 1:
            result = (result * base + scale - 1) // scale
        exponent >>= 1
        base = (base * base + scale - 1) // scale
    return Fraction(result, scale)


_EXACT_POWER_MAX_BITS = 131072


def _contraction_power_exact_or_upper(epsilon, exponent):
    """Use exact rational powers within a fixed bit budget, else an outward grid."""
    if type(exponent) is not int or exponent < 0:
        raise ValueError("contraction exponent must be a nonnegative integer")
    if exponent == 0:
        return Fraction(1)
    base = 1 - epsilon
    if base in (0, 1):
        return base ** exponent
    bits_per_power = max(base.numerator.bit_length(), base.denominator.bit_length())
    if exponent <= _EXACT_POWER_MAX_BITS // bits_per_power:
        return base ** exponent
    return _contraction_power_upper(epsilon, exponent)


def _replay_minorization(snapshot, route, receipt, path, block_length):
    role = route + "_minorization"
    proof = _strict_json(snapshot, role)
    bindings = {
        "schema": "pion-updater-doeblin-minorization-v1",
        "clock": "updater transitions including rejections",
        "lineage_sha256": receipt["lineage_sha256"],
        "updater_sha256": path["updater_sha256"],
        "theorem_sha256": receipt["theorem_sha256"],
        "initial_law_sha256": receipt["initial_law_sha256"],
    }
    if (receipt["minorization_sha256"] != _digest(snapshot, role)
            or set(proof) != set(bindings) | {"m", "epsilon", "initial_tv_upper", "j"}
            or any(proof[key] != value for key, value in bindings.items())):
        raise ValueError(f"{route}: minorization proof/source binding mismatch")
    m, j = proof["m"], proof["j"]
    epsilon, initial = _exact(proof["epsilon"]), _exact(proof["initial_tv_upper"])
    if (type(m) is not int or m < 1 or type(j) is not int or j < 1
            or not 0 < epsilon <= 1 or not 0 <= initial <= 1):
        raise ValueError(f"{route}: invalid minorization parameters")
    steps = path["saved_transition_steps"]
    origin = path["transition_step_before_burn_in"]

    def block_tv(first_step, *, exact_if_bounded=False):
        exponent = (first_step - origin) // m
        power = (_contraction_power_exact_or_upper(epsilon, exponent)
                 if exact_if_bounded else _contraction_power_upper(epsilon, exponent))
        return initial * power

    # j block transitions leave (j-1)b+1 saved-state transitions between endpoints.
    gap_steps = ((j - 1) * block_length + 1) * path["save_stride"]
    gap = (1 - _contraction_power_exact_or_upper(epsilon, gap_steps // m)) / j
    first_tv = block_tv(steps[0], exact_if_bounded=True)
    if _exact(receipt["path_tv_upper"]) < first_tv or _exact(receipt["gamma_ps_lower"]) > gap:
        raise ValueError(f"{route}: claimed TV or gap is stronger than the minorization replay")
    result = {"minorization_sha256": receipt["minorization_sha256"],
              "derived_path_tv_upper": str(first_tv), "derived_gamma_ps_lower": str(gap)}
    if route == "score":
        result["derived_block_tv_upper_bounds"] = [
            _float_outward(block_tv(step), lower=False) for step in steps[::block_length]
        ]
    return result


def _read_path(snapshot, route, plan, root, protocol):
    path = _strict_json(snapshot, route + "_lineage")
    if set(path) != {
        "schema", "route", "e_root_sha256", "chain_id", "target_law_id",
        "block_ids", "clock", "saved_transition_steps",
        "transition_step_before_burn_in", "save_stride", "updater_sha256",
    }:
        raise ValueError(f"{route}: lineage fields differ from the selected receipt schema")
    anchor = route == "anchor"
    design = protocol["anchor_design" if anchor else "dependence_design"]
    burn = design["burn_in_units" if anchor else "burn_in_blocks"]
    length = 1 if anchor else 5
    ids = [str(x) for x in plan["configuration_ids"]] if anchor else plan["score_block_ids"]
    target_law = plan["target_law_id"]
    chain = plan[route + "_chain_id"]
    if (path.get("schema") != "pion-production-lineage-v1" or path.get("route") != route
            or path.get("e_root_sha256") != root or path.get("chain_id") != chain
            or path.get("target_law_id") != target_law or path.get("block_ids") != ids
            or path.get("clock") != "updater transitions including rejections"
            or path.get("updater_sha256") != _digest(snapshot, route + "_updater")):
        raise ValueError(f"{route}: chain, ordered plan or actual updater binding mismatch")
    steps = path.get("saved_transition_steps")
    stride = path.get("save_stride")
    if (not _ordered(steps) or len(steps) != length * len(ids)
            or type(stride) is not int or stride < 1
            or any(b - a != stride for a, b in zip(steps, steps[1:]))):
        raise ValueError(f"{route}: invalid timeline for the ordered non-overlapping blocks")
    origin = path.get("transition_step_before_burn_in")
    if type(origin) is not int or origin < 0 or steps[0] - origin < burn * length * stride:
        raise ValueError(f"{route}: transition clock does not cover the declared burn-in")
    if anchor and steps != plan["trajectory_ids"]:
        raise ValueError("anchor transitions differ from the E trajectories")
    receipt = _strict_json(snapshot, route + "_coverage")
    coverage_fields = {
        "schema", "lineage_sha256", "event_scope", "theorem_sha256",
        "initial_law_sha256", "burn_in_units", "path_tv_upper",
        "gamma_ps_lower", "stationary_event_size",
    }
    minorization = receipt.get("schema") == "pion-production-path-coverage-v2-doeblin"
    if minorization:
        coverage_fields.add("minorization_sha256")
    elif route == "score":
        coverage_fields.add("marginal_tv_sha256")
    if set(receipt) != coverage_fields:
        raise ValueError(f"{route}: coverage receipt fields differ from the selected schema")
    if ((not minorization and receipt.get("schema") != "pion-production-path-coverage-v1")
            or receipt.get("lineage_sha256") != _digest(snapshot, route + "_lineage")
            or receipt.get("event_scope") != "whole predeclared scored path including selection"
            or receipt.get("theorem_sha256") != _digest(snapshot, route + "_coverage_proof")
            or receipt.get("initial_law_sha256") != _digest(snapshot, route + "_initial_law")
            or type(receipt.get("burn_in_units")) is not int or receipt["burn_in_units"] != burn):
        raise ValueError(f"{route}: initial-law, path event, or coverage proof binding mismatch")
    tv, gamma = _exact(receipt.get("path_tv_upper")), _exact(receipt.get("gamma_ps_lower"))
    size = _exact(receipt.get("stationary_event_size"))
    budget = Fraction(1 if anchor else 4, 100)
    if (not 0 <= tv <= Fraction(1, 1000) or not Fraction(1, 5) <= gamma <= 1
            or size < 0 or size + tv > budget):
        raise ValueError(f"{route}: path-TV, gap or error budget exceeds the frozen design")
    replay = _replay_minorization(snapshot, route, receipt, path, length) if minorization else {}
    return {**replay, "blocks": len(ids), "chain_id": chain, "gamma_ps_lower": str(gamma),
            "burn_in_units": burn,
            "burn_in_unit": "saved gauge-configuration state" if anchor
            else "length-5 saved-configuration macroblock",
            "path_tv_upper": str(tv),
            "stationary_event_size": str(size),
            "adjusted_event_size": str(size + tv),
            "lineage_sha256": _digest(snapshot, route + "_lineage"),
            "coverage_sha256": _digest(snapshot, route + "_coverage"),
            "coverage_proof_sha256": _digest(snapshot, route + "_coverage_proof"),
            "initial_law_sha256": _digest(snapshot, route + "_initial_law")}


def _surrogate_anchor_mean_box(snapshot, pp, plan, anchor_path, *,
                               expected_scalar_map_id, expected_scalar_map_sha256):
    if expected_scalar_map_id != ANCHOR_SCALAR_MAP_ID:
        raise ValueError("surrogate route requires the frozen PP m_eff(4) scalar map ID")
    if (expected_scalar_map_sha256 != ANCHOR_SCALAR_MAP_HASH
            or _digest(snapshot, "scalar_map") != ANCHOR_SCALAR_MAP_HASH):
        raise ValueError("surrogate route scalar-map bytes must match the frozen PP m_eff(4) map")
    if plan.get("channels", [None])[0] != "PP_n0":
        raise ValueError("surrogate scalar map requires PP_n0 as the first captured E channel")

    values = []
    failures = []
    for index, row in enumerate(pp[:, 0, :]):
        try:
            values.append(anchor_scalar(row))
        except ValueError as exc:
            values.append(np.nan)
            failures.append({"row": index, "configuration_id": plan["configuration_ids"][index],
                             "trajectory_id": plan["trajectory_ids"][index],
                             "reason": str(exc)})
    planned = len(values)
    if failures:
        first = failures[0]
        raise ValueError(
            "surrogate anchor scalar has unresolved rows: "
            f"planned={planned}, valid={planned-len(failures)}, failed={len(failures)}, abstained=0; "
            f"first configuration_id={first['configuration_id']}: {first['reason']}"
        )

    protocol = selected_protocol()
    alpha_total = _exact(anchor_path["adjusted_event_size"])
    path_tv = _exact(anchor_path["path_tv_upper"])
    gamma = _exact(anchor_path["gamma_ps_lower"])
    alpha_total_lower = _float_outward(alpha_total, lower=True)
    path_tv_upper = _float_outward(path_tv, lower=False)
    gamma_lower = _float_outward(gamma, lower=True)
    box = markov_anchor_mean_box(
        np.asarray(values, dtype=np.float64)[:, None],
        support_bounds=np.asarray([protocol["anchor_design"]["support_interval"]],
                                  dtype=np.float64),
        gamma_ps_lower=gamma_lower,
        alpha_anchor=alpha_total_lower,
        initial_law_tv_bound=path_tv_upper,
        burn_in_units=anchor_path["burn_in_units"],
        stationary_start=False,
    )
    interval = box["feature_intervals"][0]["confidence_interval"]
    return {
        "schema": "pion-surrogate-anchor-scalar-mean-box-v1",
        "map_id": ANCHOR_SCALAR_MAP_ID,
        "map_sha256": ANCHOR_SCALAR_MAP_HASH,
        "implementation_sha256": ANCHOR_SCALAR_IMPLEMENTATION_SHA256,
        "source_e_correlators_sha256": _digest(snapshot, "e_correlators"),
        "ordered_configuration_ids_sha256": sha256(
            np.asarray(plan["configuration_ids"], dtype="<i8").tobytes()
        ).hexdigest(),
        "interval": [interval[0], interval[1]],
        "denominator": {"planned": planned, "valid": planned, "failed": 0, "abstained": 0},
        "coverage_probability_lower_bound": box["joint_coverage_probability_lower_bound"],
        "coverage_miss_upper": str(alpha_total),
        "stationary_event_size": anchor_path["stationary_event_size"],
        "path_tv_upper": anchor_path["path_tv_upper"],
        "gamma_ps_lower": anchor_path["gamma_ps_lower"],
        "burn_in_units": anchor_path["burn_in_units"],
        "mean_box_method": box["method"],
        "certified": False,
    }


def _inspect(snapshot, expected_root, expected_plan, reference, *,
             expected_scalar_map_id=None, expected_scalar_map_sha256=None):
    if not isinstance(snapshot, SourceByteSnapshot):
        raise ValueError("Pion production intake needs one captured SourceByteSnapshot")
    if not snapshot.expected_hashes:
        raise ValueError("Pion production snapshot has no pinned source hashes")
    source_verification = verify_source_snapshot(snapshot, dict(snapshot.expected_hashes))
    if source_verification.get("status") != "verified":
        raise ValueError("Pion production snapshot contains missing or hash-mismatched bytes")
    root = _digest(snapshot, "e_root")
    manifest = _strict_json(snapshot, "e_root")
    if root != expected_root or manifest.get("schema") != "pion-production-e-root-v1":
        raise ValueError("pinned E-root mismatch")
    plan = _strict_json(snapshot, "run_spec")
    protocol = selected_protocol()
    plan_fields = {
        "schema", "split", "protocol_id", "ensemble", "channels", "folding",
        "temporal_boundary", "score_chain_id", "anchor_chain_id", "target_law_id",
        "configuration_ids", "trajectory_ids", "score_block_ids", "pp_order",
        "dimension_order",
    }
    if (set(plan) != plan_fields
            or plan.get("schema") != "pion-production-plan-v1"
            or plan.get("split") != "open candidate-blind E calibration"
            or plan.get("protocol_id") != protocol["protocol_id"]
            or plan.get("ensemble") != protocol["target"]["ensemble"]
            or plan.get("channels") != protocol["reference_fit"]["channels"]
            or plan.get("pp_order") != protocol["reference_fit"]["channels"][:3]
            or plan.get("dimension_order") != "configuration,channel,time"
            or plan.get("folding") != protocol["reference_fit"]["folding"]
            or plan.get("temporal_boundary") != "periodic"
            or manifest.get("run_spec_sha256") != expected_plan
            or expected_plan != _digest(snapshot, "run_spec")):
        raise ValueError("RunSpec E split, channels, ensemble, or folding mismatch")
    if set(manifest) != {
        "schema", "run_spec_sha256", "reference_claim_sha256",
        "reference_members", "anchor_members", "member_table",
    }:
        raise ValueError("E-root manifest has unknown or missing members")
    if (any(not isinstance(plan.get(key), str) or not plan[key].strip()
            for key in ("score_chain_id", "anchor_chain_id", "target_law_id"))
            or plan["score_chain_id"] == plan["anchor_chain_id"]):
        raise ValueError("distinct planned anchor and score chains are required")
    # Both roles consume every ordered time/channel of the very same E rows.
    raw_hash = _digest(snapshot, "e_correlators")
    if (manifest.get("reference_members") != {"scope": "all E rows", "source_sha256": raw_hash}
            or manifest.get("anchor_members") != manifest["reference_members"]
            or manifest.get("reference_claim_sha256") != reference
            or reference != _digest(snapshot, "reference_claim")):
        raise ValueError("reference and anchor must share frozen E members and reference claim")
    reference_claim = _strict_json(snapshot, "reference_claim")
    # Bind upstream fit inputs before constructing the downstream E-root.
    # Referencing the root itself from the claim would make the hashes circular.
    if reference_claim != {
        "schema": "pion-reference-fit-inputs-v1",
        "run_spec_sha256": expected_plan,
        "e_correlators_sha256": raw_hash,
        "reference_fit_sha256": _canonical_sha256(protocol["reference_fit"]),
        "fit_output_sha256": _digest(snapshot, "reference_fit_output"),
    }:
        raise ValueError("upstream reference claim does not bind the planned E rows, fit protocol and output")
    pp = _read_e_rows(
        snapshot, plan, protocol["anchor_design"]["planned_anchor_units"],
        manifest["member_table"], raw_hash,
    )
    ids = plan.get("score_block_ids")
    if (not isinstance(ids, list) or len(ids) != protocol["dependence_design"]["planned_scored_blocks"]
            or not all(isinstance(i, str) and i.strip() for i in ids) or len(set(ids)) != len(ids)):
        raise ValueError("score plan must list every unique block ID")
    paths = {r: _read_path(snapshot, r, plan, root, protocol) for r in ("score", "anchor")}
    score_replay = paths["score"]
    if "derived_block_tv_upper_bounds" in score_replay:
        marginal_bounds = score_replay.pop("derived_block_tv_upper_bounds")
        marginal_source = score_replay["coverage_sha256"]
    else:
        marginal = read_per_block_tv_bounds(
            snapshot, source_name="score_marginal_tv", expected_target_law_id=plan["target_law_id"],
            expected_burn_in_blocks=protocol["dependence_design"]["burn_in_blocks"],
            expected_ordered_block_ids=ids)
        score_path = _strict_json(snapshot, "score_coverage")
        if (marginal["status"] != "VALID_SOURCE_BINDING"
                or score_path.get("marginal_tv_sha256") != _digest(snapshot, "score_marginal_tv")):
            raise ValueError("score marginal TV does not match the full ordered plan and coverage receipt")
        marginal_bounds = marginal["tv_upper_bounds"]
        marginal_source = marginal["source_sha256"]
    target = _strict_json(snapshot, "target_receipt")
    if (target.get("schema") != "pion-production-target-v1" or target.get("e_root_sha256") != root
            or target.get("units") != protocol["target"]["units"]
            or target.get("target") != protocol["target"]["observable"]
            or target.get("scope") != "all feasible spectral branches"
            or target.get("anchor_coverage_sha256") != _digest(snapshot, "anchor_coverage")
            or target.get("branch_coverage_proof_sha256") != _digest(snapshot, "target_proof")):
        raise ValueError("target is not bound to E, the physical units, and captured coverage sources")
    route = target.get("route")
    if route not in ("direct_physical_A_star", "surrogate_signed_difference"):
        raise ValueError("unknown target bridge route")
    if route == "surrogate_signed_difference" and target.get("scalar_map_sha256") != _digest(snapshot, "scalar_map"):
        raise ValueError("surrogate signed differences must bind the captured scalar map")
    fields = {"schema", "e_root_sha256", "units", "target", "scope", "anchor_coverage_sha256",
              "branch_coverage_proof_sha256", "route", "branch_intervals", "projection_miss_upper"}
    if route == "surrogate_signed_difference":
        fields.update({"scalar_map_sha256", "scalar_map_domain_receipt_sha256",
                       "bound_over_R", "branch_quantity"})
        if target.get("branch_quantity") != "ideal_acosh_of_shared_binary64_ratio_minus_m_star":
            raise ValueError("C/R branches must bound the ideal shared-ratio map minus physical m_star")
    if set(target) != fields:
        raise ValueError("target receipt must use exactly one selected route")
    scalar_domain = None
    if route == "surrogate_signed_difference":
        domain_sha256 = _digest(snapshot, "scalar_map_domain_receipt")
        if target.get("scalar_map_domain_receipt_sha256") != domain_sha256:
            raise ValueError("surrogate target does not bind the captured scalar-map domain receipt")
        scalar_domain = _read_scalar_map_domain(
            snapshot, plan, root, target["scalar_map_sha256"],
        )
    target_proof = _read_target_proof(snapshot, target, plan, root)
    miss = _exact(target["projection_miss_upper"])
    if miss < 0 or miss + Fraction(paths["anchor"]["adjusted_event_size"]) > Fraction(1, 100):
        raise ValueError("target projection and anchor event exhaust the 0.01 budget")
    branches = target.get("branch_intervals")
    if not isinstance(branches, dict) or not branches:
        raise ValueError("nonempty named spectral branches required")
    source_claimed_intervals = []
    for key, endpoints in branches.items():
        if not key.strip() or not isinstance(endpoints, list) or len(endpoints) != 2:
            raise ValueError("malformed branch endpoints")
        lo, hi = map(_exact, endpoints)
        if lo > hi:
            raise ValueError("reversed branch interval")
        source_claimed_intervals.append((lo, hi))
    intervals = source_claimed_intervals
    scalar_map_error = Fraction.from_float(SCALAR_MAP_ROUNDING_ABS_UPPER)
    if route == "surrogate_signed_difference":
        # The four-moment bridge is exact-real acosh of the common stored r;
        # the scalar reader returns a rounded binary64 representative of that
        # value. Widen each signed branch once before computing C/R and masses.
        intervals = [(lo - scalar_map_error, hi + scalar_map_error)
                     for lo, hi in source_claimed_intervals]
    difference_lower = min(lo for lo, _ in intervals)
    difference_upper = max(hi for _, hi in intervals)
    ratio = None
    scalar_mean_box = None
    mass_intervals = None
    if route == "direct_physical_A_star":
        lower, upper = difference_lower, difference_upper
        if lower < Fraction(1, 10) or upper > 3:
            raise ValueError("physical A* is outside the frozen mass domain")
    else:
        ratio = max(abs(difference_lower), abs(difference_upper)) / Fraction(29, 10)
        if not ratio <= _exact(target["bound_over_R"]) <= Fraction(1, 100):
            raise ValueError("C/R claim understates the joint signed branches or exceeds 0.01")
        scalar_mean_box = _surrogate_anchor_mean_box(
            snapshot, pp, plan, paths["anchor"],
            expected_scalar_map_id=expected_scalar_map_id,
            expected_scalar_map_sha256=expected_scalar_map_sha256,
        )
        scalar_lower, scalar_upper = (
            Fraction.from_float(float(value)) for value in scalar_mean_box["interval"]
        )
        mass_intervals = {
            branch_id: [str(scalar_lower - branch_upper), str(scalar_upper - branch_lower)]
            for branch_id, (branch_lower, branch_upper) in zip(branches, intervals)
        }
        lower = min(scalar_lower - branch_upper for _, branch_upper in intervals)
        upper = max(scalar_upper - branch_lower for branch_lower, _ in intervals)
        if lower < Fraction(1, 10) or upper > 3:
            raise ValueError("surrogate-derived physical target set is outside [0.1,3.0]")

    target_receipt_sha256 = _digest(snapshot, "target_receipt")
    if scalar_mean_box is None:
        target_set_receipt_sha256 = target_receipt_sha256
    else:
        target_set_payload = {
            "schema": "pion-surrogate-physical-target-set-v1",
            "e_root_sha256": root,
            "target_receipt_sha256": target_receipt_sha256,
            "target_proof_sha256": _digest(snapshot, "target_proof"),
            "target_math_proof_sha256": _digest(snapshot, "target_math_proof"),
            "scalar_map_domain_receipt_sha256": _digest(snapshot, "scalar_map_domain_receipt"),
            "scalar_map_domain_proof_sha256": _digest(snapshot, "scalar_map_domain_proof"),
            "scalar_mean_box": scalar_mean_box,
            "anchor_path_receipts": {
                key: paths["anchor"][key]
                for key in (
                    "lineage_sha256", "coverage_sha256", "coverage_proof_sha256",
                    "initial_law_sha256", "gamma_ps_lower", "path_tv_upper",
                    "adjusted_event_size",
                )
            },
            "branch_difference_intervals": {
                key: [str(lo), str(hi)] for key, (lo, hi) in zip(branches, intervals)
            },
            "ideal_branch_difference_intervals": {
                key: [str(lo), str(hi)]
                for key, (lo, hi) in zip(branches, source_claimed_intervals)
            },
            "scalar_map_rounding_abs_upper": str(scalar_map_error),
            "mass_intervals": mass_intervals,
            "projection_miss_upper": str(miss),
            "coverage_miss_upper": str(miss + Fraction(paths["anchor"]["adjusted_event_size"])),
        }
        target_set_receipt_sha256 = sha256(
            json.dumps(target_set_payload, sort_keys=True, separators=(",", ":"),
                       allow_nan=False).encode()
        ).hexdigest()
    return {"e_root_sha256": root, "reference_sha256": reference, "raw_e_sha256": raw_hash,
            "run_spec_sha256": _digest(snapshot, "run_spec"),
            "paths": paths, "ordered_score_marginal_tv_sha256": marginal_source,
            "ordered_score_marginal_tv_upper_bounds": marginal_bounds,
            "ordered_score_block_ids": list(ids),
            "target_route": route, "branches": len(intervals),
            "branch_intervals": {key: [str(lo), str(hi)] for key, (lo, hi) in zip(branches, intervals)},
            "source_claimed_branch_intervals": {
                key: [str(lo), str(hi)]
                for key, (lo, hi) in zip(branches, source_claimed_intervals)
            },
            "target_receipt_sha256": target_receipt_sha256,
            "target_proof_sha256": _digest(snapshot, "target_proof"),
            "target_set_receipt_sha256": target_set_receipt_sha256,
            "scalar_mean_box": scalar_mean_box,
            "scalar_map_domain": scalar_domain,
            "target_projection_proof": target_proof,
            "surrogate_target_proof": target_proof if scalar_domain is not None else None,
            "surrogate_mass_intervals": mass_intervals,
            "signed_difference_hull": [str(difference_lower), str(difference_upper)],
            "interval_hull": [str(lower), str(upper)],
            "projection_miss_upper": str(miss),
            "anchor_event_adjusted_size": paths["anchor"]["adjusted_event_size"],
            "target_coverage_miss_upper": str(
                miss + Fraction(paths["anchor"]["adjusted_event_size"])
            ),
            "common_bias_over_R": None if ratio is None else str(ratio)}


def read_pion_production_snapshot(
    snapshot, *, expected_e_root_sha256, expected_run_spec_sha256, expected_reference_sha256,
    expected_scalar_map_id=None, expected_scalar_map_sha256=None,
):
    """Inspect a single independently pinned open package without changing RunState."""
    result = {"certified": False, "physical_score": None, "source_authority_authenticated": False,
              "coverage_authenticated": False, "source_independence_authenticated": False}
    try:
        replay = _inspect(
            snapshot, expected_e_root_sha256, expected_run_spec_sha256,
            expected_reference_sha256,
            expected_scalar_map_id=expected_scalar_map_id,
            expected_scalar_map_sha256=expected_scalar_map_sha256,
        )
    except (ValueError, TypeError, KeyError, OSError, ZeroDivisionError, EOFError, BadZipFile) as exc:
        return {**result, "status": "ABSTAIN_PION_PRODUCTION_INTAKE", "reason": str(exc)}
    return {**result, "status": "STRUCTURALLY_REPLAYED_NOT_CERTIFIED", **replay}
