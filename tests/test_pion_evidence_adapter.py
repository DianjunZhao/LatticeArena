import copy
import hashlib
import json
from decimal import Decimal
from fractions import Fraction

import pytest

from core.evidence import evidence_envelope
from core.receipts import denominator, run_receipt, scenario_spec
from core.source_integrity import capture_source_snapshot
from core.state import RunState
from tasks.pion_projection.evidence_adapter import (
    apply_pion_statistical_evidence_gate,
    score_map_sha256,
)
from tasks.pion_projection.bounded_block_risk_contract import selected_protocol


H = [f"{i:064x}" for i in range(1, 30)]
ANCHOR_MAP_ID = "fixture-anchor-scalar-map-v1"
ANCHOR_MAP_HASH = H[6]


def _source_hashes():
    return {
        "score": {
            "manifest": H[0],
            "score_map": score_map_sha256(),
            "block_chain_receipt": H[1],
            "gamma_ps_receipt": H[2],
            "initial_law_tv_receipt": H[3],
            "review_receipt": H[4],
        },
        "anchor": {
            "manifest": H[5],
            "scalar_map": ANCHOR_MAP_HASH,
            "coverage_receipt": H[7],
            "common_bias_receipt": H[8],
            "branch_coverage_receipt": H[19],
            "anchor_chain_receipt": H[15],
            "gamma_ps_receipt": H[16],
            "initial_law_tv_receipt": H[17],
            "support_receipt": H[18],
            "score_anchor_independence_receipt": H[9],
            "review_receipt": H[10],
        },
    }


def _review(receipt_hash):
    return {
        "status": "reviewed",
        "receipt_sha256": receipt_hash,
        "scope_sha256": H[11],
        "reviewer_role_claim": "independent",
        "independence_claim_sha256": H[12],
    }


def _envelopes(*, score_gamma=0.2, score_tv=0.001, score_burn_in=8,
               anchor_gamma=0.2, anchor_tv=0.001, anchor_burn_in=8,
               score_chain_id="score-chain", anchor_chain_id="anchor-chain"):
    hashes = _source_hashes()
    score = evidence_envelope(
        "pion_projection", "score_dependence",
        chain={
            "chain_id": score_chain_id,
            "split_id": "score-development",
            "state_unit": "length-5 saved-configuration macroblock",
            "manifest_sha256": hashes["score"]["manifest"],
        },
        observable={
            "map_id": "pion-bounded-block-risk-selected-v1/bounded-score-map",
            "map_sha256": hashes["score"]["score_map"],
            "support": {"lower": -1, "upper": 1, "unit": "bounded score"},
        },
        method={
            "name": "markov_pseudo_gap_bernstein",
            "version": "fixture-v1",
            "assumptions": ["fixed score map over saved macroblocks"],
        },
        dependence={
            "mode": "markov",
            "assumptions": ["the receipt covers the exact saved-state chain"],
            "gamma_ps_lower": score_gamma,
            "tv_bound_after_burn_in": score_tv,
            "burn_in": {
                "unit": "length-5 saved-configuration macroblock",
                "count": score_burn_in,
            },
        },
        confidence={
            "family_id": "pion-bounded-block-risk-selected-v1/score-F3",
            "alpha_total": 0.05,
            "alpha_allocated": 0.04,
            "family_size": 3,
        },
        source_hashes=hashes["score"],
        review=_review(hashes["score"]["review_receipt"]),
    )
    anchor = evidence_envelope(
        "pion_projection", "anchor_coverage",
        chain={
            "chain_id": anchor_chain_id,
            "split_id": "anchor-evidence",
            "state_unit": "saved gauge-configuration state",
            "manifest_sha256": hashes["anchor"]["manifest"],
        },
        observable={
            "map_id": ANCHOR_MAP_ID,
            "map_sha256": ANCHOR_MAP_HASH,
            "support": {"lower": 0.1, "upper": 3.0, "unit": "a_t m_pi"},
        },
        method={
            "name": "markov_pseudo_gap_bernstein",
            "version": "fixture-v1",
            "assumptions": ["one fixed bounded scalar is emitted by each anchor-chain state"],
        },
        dependence={
            "mode": "markov",
            "assumptions": ["homogeneous anchor Markov chain with a reviewed pseudo-gap bound"],
            "gamma_ps_lower": anchor_gamma,
            "tv_bound_after_burn_in": anchor_tv,
            "burn_in": {
                "unit": "saved gauge-configuration state",
                "count": anchor_burn_in,
            },
        },
        confidence={
            "family_id": "pion-bounded-block-risk-selected-v1/anchor",
            "alpha_total": 0.05,
            "alpha_allocated": 0.01,
            "family_size": 1,
        },
        source_hashes=hashes["anchor"],
        review=_review(hashes["anchor"]["review_receipt"]),
    )
    return {"score": score, "anchor": anchor}, hashes


def _receipt(*, score_planned=12000, score_valid=12000, anchor_planned=4000,
             anchor_valid=4000):
    scenario = scenario_spec(
        "pion-statistical-evidence-fixture", "planned score or anchor unit",
        "synthetic task adapter interface fixture",
    )
    return run_receipt(
        scenario,
        {
            "score_family_blocks": denominator(
                "paired score value", planned=score_planned, valid=score_valid,
            ),
            "anchor_units": denominator(
                "anchor Markov-chain scalar state", planned=anchor_planned,
                valid=anchor_valid,
            ),
        },
        artifact_hashes={"fixture": H[13]},
        text_flow="fixture envelopes -> task protocol checks -> bundle gate -> draft or abstain",
    )


def _ready_state():
    state = RunState()
    for stage in ("operator", "reference", "numerical"):
        state.set(stage, "draft", evidence=f"synthetic {stage} prerequisite")
        state.set(stage, "validated", evidence_hash=H[14])
    return state


def _score_map_bytes():
    protocol = selected_protocol()
    score = protocol["score"]
    payload = {
        "protocol_id": protocol["protocol_id"],
        "prediction_domain": score["prediction_domain"],
        "units": score["units"],
        "R": score["R"],
        "formula": score["formula"],
        "clipping_interval": score["clipping_interval"],
        "failure_policy": score["failure_policy"],
    }
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    assert hashlib.sha256(encoded).hexdigest() == score_map_sha256()
    return encoded


def _branch_coverage_receipt_bytes(map_hash, rows, *, target_hash=H[14],
                                   branch_ids=None):
    branch_set_hash = hashlib.sha256(json.dumps(
        rows, sort_keys=True, separators=(",", ":"),
    ).encode()).hexdigest()
    payload = {
        "schema": "pion-anchor-branch-coverage-v1",
        "target_reference_sha256": target_hash,
        "anchor_scalar_map_sha256": map_hash,
        "review_scope_sha256": H[11],
        "branch_set_sha256": branch_set_hash,
        "branch_ids": branch_ids or [row["branch_id"] for row in rows],
        "coverage_scope": "all-feasible-spectrum-branches",
        "coverage_method": "synthetic fixture only",
    }
    return json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()


def _common_bias_receipt_bytes(map_hash, *, bound=0.01, branch_bound=None,
                               target_hash=H[14]):
    branch_bound = bound if branch_bound is None else branch_bound
    branch_radius = Decimal(str(branch_bound)) * Decimal("2.9")
    branch_rows = [{
        "branch_id": "all-feasible-branches",
        "lower": str(-branch_radius),
        "upper": str(branch_radius),
    }]
    branch_coverage = _branch_coverage_receipt_bytes(
        map_hash, branch_rows, target_hash=target_hash,
    )
    payload = {
        "schema": "pion-anchor-common-bias-receipt-v2",
        "status": "reviewed_claim",
        "map_id": ANCHOR_MAP_ID,
        "map_sha256": map_hash,
        "target_reference_sha256": target_hash,
        "review_scope_sha256": H[11],
        "quantity": "abs(E[anchor_scalar_map]-m_star)/R",
        "bound_over_R": bound,
        "support_interval": [0.1, 3.0],
        "branch_coverage_receipt_sha256": hashlib.sha256(branch_coverage).hexdigest(),
        "branch_difference_intervals": branch_rows,
        "branch_set_sha256": hashlib.sha256(json.dumps(
            branch_rows, sort_keys=True, separators=(",", ":"),
        ).encode()).hexdigest(),
    }
    return json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()


def _rewrite_common_bias_pair(root, paths, hashes, envelopes, map_hash, *,
                              bound=0.01, branch_bound=None, coverage_ids=None):
    document = json.loads(_common_bias_receipt_bytes(
        map_hash, bound=bound, branch_bound=branch_bound,
    ))
    coverage_payload = _branch_coverage_receipt_bytes(
        map_hash, document["branch_difference_intervals"],
        branch_ids=coverage_ids,
    )
    coverage_path = root / paths["anchor"]["branch_coverage_receipt"]
    coverage_path.write_bytes(coverage_payload)
    document["branch_coverage_receipt_sha256"] = hashlib.sha256(
        coverage_payload,
    ).hexdigest()
    bias_payload = json.dumps(document, sort_keys=True, separators=(",", ":")).encode()
    bias_path = root / paths["anchor"]["common_bias_receipt"]
    bias_path.write_bytes(bias_payload)
    for name, payload in (("branch_coverage_receipt", coverage_payload),
                          ("common_bias_receipt", bias_payload)):
        digest = hashlib.sha256(payload).hexdigest()
        hashes["anchor"][name] = digest
        envelopes["anchor"]["source_hashes"][name] = digest


def _materialize_source_bytes(root, envelopes, hashes):
    paths = {}
    anchor_map_hash = hashlib.sha256(b"synthetic:anchor:scalar_map").hexdigest()
    for route in ("score", "anchor"):
        route_paths = {}
        for name in tuple(hashes[route]):
            if route == "score" and name == "score_map":
                payload = _score_map_bytes()
            elif route == "anchor" and name == "scalar_map":
                payload = b"synthetic:anchor:scalar_map"
            elif route == "anchor" and name == "common_bias_receipt":
                payload = _common_bias_receipt_bytes(anchor_map_hash)
            elif route == "anchor" and name == "branch_coverage_receipt":
                rows = json.loads(_common_bias_receipt_bytes(anchor_map_hash))[
                    "branch_difference_intervals"
                ]
                payload = _branch_coverage_receipt_bytes(anchor_map_hash, rows)
            else:
                payload = f"synthetic:{route}:{name}".encode()
            digest = hashlib.sha256(payload).hexdigest()
            relative_path = f"{route}-{name}.bin"
            (root / relative_path).write_bytes(payload)
            route_paths[name] = relative_path
            hashes[route][name] = digest
            envelopes[route]["source_hashes"][name] = digest
            if name == "manifest":
                envelopes[route]["chain"]["manifest_sha256"] = digest
            elif name == "review_receipt":
                envelopes[route]["review"]["receipt_sha256"] = digest
            elif route == "score" and name == "score_map":
                envelopes[route]["observable"]["map_sha256"] = digest
            elif route == "anchor" and name == "scalar_map":
                envelopes[route]["observable"]["map_sha256"] = digest
                anchor_map_hash = digest
        paths[route] = route_paths
    assert anchor_map_hash is not None
    return paths, anchor_map_hash


def _apply(state, envelopes, hashes, receipt=None, *, common_bias=0.01,
           anchor_map_hash=ANCHOR_MAP_HASH, source_root=None,
           source_paths_by_envelope=None, source_snapshots_by_envelope=None,
           require_source_bytes=False, source_byte_mode="legacy_diagnostic", **pins):
    return apply_pion_statistical_evidence_gate(
        state,
        envelopes,
        _receipt() if receipt is None else receipt,
        anchor_scalar_map_id=ANCHOR_MAP_ID,
        anchor_scalar_map_sha256=anchor_map_hash,
        common_bias_bound_over_R=common_bias,
        required_source_hashes_by_envelope=hashes,
        source_root=source_root,
        source_paths_by_envelope=source_paths_by_envelope,
        source_snapshots_by_envelope=source_snapshots_by_envelope,
        require_source_bytes=require_source_bytes, source_byte_mode=source_byte_mode, **pins,
    )


def test_pion_statistical_adapter_binds_selected_f3_defaults_and_stops_at_draft():
    envelopes, hashes = _envelopes()
    state = _ready_state()
    result = _apply(state, envelopes, hashes)
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["run_state"]["status"]["statistical"] == "draft"
    assert result["certified"] is False
    assert result["physical_score"] is None
    assert result["chain_identity_checks"][0]["independence_proven"] is False


def test_pion_statistical_adapter_abstains_without_upstream_reference_and_anchor_map():
    envelopes, hashes = _envelopes()
    state = RunState()
    result = _apply(state, envelopes, hashes)
    assert result["status"] == "ABSTAIN_PION_STATISTICAL_ADAPTER"
    assert state.status["statistical"] == "abstained"
    assert any("reference stage must be validated" in item for item in result["reasons"])


def test_pion_statistical_adapter_abstains_below_score_gap_or_above_common_bias_cap():
    envelopes, hashes = _envelopes(score_gamma=0.19)
    result = _apply(_ready_state(), envelopes, hashes)
    assert result["status"] == "ABSTAIN_PION_STATISTICAL_ADAPTER"
    assert any("gamma_ps" in item for item in result["reasons"])

    envelopes, hashes = _envelopes()
    result = _apply(_ready_state(), envelopes, hashes, common_bias=0.0101)
    assert result["status"] == "ABSTAIN_PION_STATISTICAL_ADAPTER"
    assert any("C/R" in item for item in result["reasons"])


def test_pion_statistical_adapter_applies_markov_anchor_gap_tv_and_burn_in_gates():
    for kwargs, expected_reason in (
        ({"anchor_gamma": 0.19}, "anchor: gamma_ps"),
        ({"anchor_tv": 0.0011}, "anchor: post-burn-in TV"),
        ({"anchor_burn_in": 7}, "anchor: burn-in"),
    ):
        envelopes, hashes = _envelopes(**kwargs)
        result = _apply(_ready_state(), envelopes, hashes)
        assert result["status"] == "ABSTAIN_PION_STATISTICAL_ADAPTER"
        assert any(expected_reason in item for item in result["reasons"])

    envelopes, hashes = _envelopes()
    envelopes["score"]["dependence"] = {
        "mode": "finite_dependence",
        "assumptions": ["fixture non-Markov route"],
        "dependence_radius": 0,
        "graph_sha256": H[0],
    }
    result = _apply(_ready_state(), envelopes, hashes)
    assert result["status"] == "ABSTAIN_PION_STATISTICAL_ADAPTER"
    assert any("score: selected primary route requires a bounded Markov chain" in item
               for item in result["reasons"])


def test_pion_statistical_adapter_abstains_when_score_tv_or_burn_in_misses_plan():
    envelopes, hashes = _envelopes(score_tv=0.0011)
    result = _apply(_ready_state(), envelopes, hashes)
    assert result["status"] == "ABSTAIN_PION_STATISTICAL_ADAPTER"
    assert any("TV bound" in item for item in result["reasons"])

    envelopes, hashes = _envelopes(score_burn_in=7)
    result = _apply(_ready_state(), envelopes, hashes)
    assert result["status"] == "ABSTAIN_PION_STATISTICAL_ADAPTER"
    assert any("burn-in" in item for item in result["reasons"])


def test_pion_statistical_adapter_abstains_on_wrong_plan_or_chain_identity():
    envelopes, hashes = _envelopes()
    wrong_plan = _receipt(score_planned=11999, score_valid=11999)
    result = _apply(_ready_state(), envelopes, hashes, wrong_plan)
    assert result["status"] == "ABSTAIN_PION_STATISTICAL_ADAPTER"
    assert any("planned 11999" in item for item in result["reasons"])

    envelopes, hashes = _envelopes(anchor_chain_id="score-chain")
    result = _apply(_ready_state(), envelopes, hashes)
    assert result["status"] == "ABSTAIN_EVIDENCE_BUNDLE"
    assert result["run_state"]["status"]["statistical"] == "abstained"


def test_pion_statistical_adapter_does_not_accept_stale_map_hashes():
    envelopes, hashes = _envelopes()
    envelopes = copy.deepcopy(envelopes)
    envelopes["anchor"]["observable"]["map_sha256"] = H[18]
    result = _apply(_ready_state(), envelopes, hashes)
    assert result["status"] == "ABSTAIN_PION_STATISTICAL_ADAPTER"
    assert any("observable-map hash" in item for item in result["reasons"])


def test_pion_statistical_adapter_abstains_on_incomplete_source_hash_map():
    envelopes, hashes = _envelopes()
    bad_hashes = copy.deepcopy(hashes)
    del bad_hashes["anchor"]["common_bias_receipt"]
    result = _apply(_ready_state(), envelopes, bad_hashes)
    assert result["status"] == "ABSTAIN_PION_STATISTICAL_ADAPTER"
    assert any("common_bias_receipt" in item for item in result["reasons"])

    result = apply_pion_statistical_evidence_gate(
        _ready_state(),
        envelopes,
        _receipt(),
        anchor_scalar_map_id=ANCHOR_MAP_ID,
        anchor_scalar_map_sha256=ANCHOR_MAP_HASH,
        common_bias_bound_over_R=0.01,
        required_source_hashes_by_envelope={"score": hashes["score"]},
    )
    assert result["status"] == "ABSTAIN_PION_STATISTICAL_ADAPTER"
    assert any("exactly score and anchor routes" in item for item in result["reasons"])


def test_pion_source_byte_gate_is_required_and_verified_bundle_stops_at_draft(tmp_path):
    envelopes, hashes = _envelopes()
    missing_paths_state = _ready_state()
    missing_paths = _apply(missing_paths_state, envelopes, hashes,
                           require_source_bytes=True)
    assert missing_paths["status"] == "ABSTAIN_PION_STATISTICAL_ADAPTER"
    assert missing_paths_state.status["statistical"] == "abstained"
    assert any("requires both source_root" in item for item in missing_paths["reasons"])

    envelopes, hashes = _envelopes()
    paths, anchor_map_hash = _materialize_source_bytes(tmp_path, envelopes, hashes)
    state = _ready_state()
    result = _apply(
        state,
        envelopes,
        hashes,
        anchor_map_hash=anchor_map_hash,
        source_root=tmp_path,
        source_paths_by_envelope=paths,
        require_source_bytes=True,
    )

    production = _apply(
        _ready_state(), envelopes, hashes, anchor_map_hash=anchor_map_hash,
        source_root=tmp_path, source_paths_by_envelope=paths, require_source_bytes=True,
        source_byte_mode="production",
    )
    assert production["status"] == "ABSTAIN_PION_PRODUCTION_STATISTICAL_GATE"
    assert production["production_intake"]["status"] == "ABSTAIN_PION_PRODUCTION_INTAKE"
    bypass = _apply(
        _ready_state(), envelopes, hashes, anchor_map_hash=anchor_map_hash,
        require_source_bytes=False, source_byte_mode="production",
    )
    assert bypass["status"] == "ABSTAIN_PION_PRODUCTION_STATISTICAL_GATE"
    assert any("production mode requires source bytes" in item for item in bypass["reasons"])
    assert result["source_byte_mode"] == "legacy_diagnostic"
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["source_byte_identity_verified"] is True
    assert result["source_verification"]["root_binding"] == {
        "status": "same_root", "root_count": 1, "roots_disclosed": False,
    }
    assert result["source_verification"]["capture_mode"] == "single_composite_capture"
    assert len(result["source_verification"]["snapshot_bundle_sha256"]) == 64
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file",
        "planned": 17,
        "valid": 17,
        "failed": 0,
        "abstained": 0,
        "not_run": 0,
    }
    assert result["common_bias_receipt_verification"]["status"] == (
        "branch_arithmetic_replayed_not_certified"
    )
    assert result["common_bias_receipt_verification"]["denominator"] == {
        "unit": "captured_common_bias_receipt_claim", "planned": 1,
        "valid": 1, "failed": 0, "abstained": 0, "not_run": 0,
    }
    assert result["run_state"]["status"]["statistical"] == "draft"
    assert result["physical_score"] is None


def test_pion_source_snapshot_bundle_rejects_different_package_roots(tmp_path):
    envelopes, hashes = _envelopes()
    score_root = tmp_path / "score-package"
    anchor_root = tmp_path / "anchor-package"
    score_root.mkdir()
    anchor_root.mkdir()
    score_paths, _ = _materialize_source_bytes(score_root, envelopes, hashes)
    anchor_paths, anchor_map_hash = _materialize_source_bytes(anchor_root, envelopes, hashes)
    snapshots = {
        "score": capture_source_snapshot(
            score_root, hashes["score"], score_paths["score"],
        ),
        "anchor": capture_source_snapshot(
            anchor_root, hashes["anchor"], anchor_paths["anchor"],
        ),
    }

    result = _apply(
        _ready_state(), envelopes, hashes,
        anchor_map_hash=anchor_map_hash,
        source_snapshots_by_envelope=snapshots,
        require_source_bytes=True,
    )

    assert result["status"] == "ABSTAIN_PION_SOURCE_ROOT_MISMATCH"
    assert result["source_verification"]["root_binding"] == {
        "status": "different_roots", "root_count": 2, "roots_disclosed": False,
    }
    assert result["source_verification"]["denominator"]["planned"] == 17
    assert result["run_state"]["status"]["statistical"] == "abstained"
    assert result["physical_score"] is None


def test_pion_source_snapshot_bundle_survives_path_changes_after_reader_capture(tmp_path):
    envelopes, hashes = _envelopes()
    paths, anchor_map_hash = _materialize_source_bytes(tmp_path, envelopes, hashes)
    snapshots = {
        route: capture_source_snapshot(tmp_path, hashes[route], paths[route])
        for route in ("score", "anchor")
    }
    score_input = snapshots["score"].read_bytes("score_map")
    (tmp_path / paths["anchor"]["common_bias_receipt"]).write_bytes(
        b"changed after the reader captured its input bytes"
    )

    result = _apply(
        _ready_state(), envelopes, hashes,
        anchor_map_hash=anchor_map_hash,
        source_snapshots_by_envelope=snapshots,
        require_source_bytes=True,
    )

    assert hashlib.sha256(score_input).hexdigest() == hashes["score"]["score_map"]
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 17, "valid": 17,
        "failed": 0, "abstained": 0, "not_run": 0,
    }
    assert result["common_bias_receipt_verification"]["denominator"]["valid"] == 1
    assert result["physical_score"] is None


def test_pion_source_byte_gate_abstains_if_one_receipt_file_is_tampered(tmp_path):
    envelopes, hashes = _envelopes()
    paths, anchor_map_hash = _materialize_source_bytes(tmp_path, envelopes, hashes)
    tampered_path = tmp_path / paths["anchor"]["common_bias_receipt"]
    tampered_path.write_bytes(b"tampered after receipt creation")

    state = _ready_state()
    result = _apply(
        state,
        envelopes,
        hashes,
        anchor_map_hash=anchor_map_hash,
        source_root=tmp_path,
        source_paths_by_envelope=paths,
        require_source_bytes=True,
    )

    assert result["status"] == "ABSTAIN_SOURCE_BYTES"
    assert result["source_verification"]["denominator"]["planned"] == 17
    assert result["source_verification"]["denominator"]["valid"] == 16
    assert result["source_verification"]["denominator"]["failed"] == 1
    assert state.status["statistical"] == "abstained"


def test_snapshot_common_bias_receipt_cannot_be_understated_by_caller(tmp_path):
    envelopes, hashes = _envelopes()
    paths, anchor_map_hash = _materialize_source_bytes(tmp_path, envelopes, hashes)
    _rewrite_common_bias_pair(
        tmp_path, paths, hashes, envelopes, anchor_map_hash, bound=0.005,
    )
    snapshots = {
        route: capture_source_snapshot(tmp_path, hashes[route], paths[route])
        for route in ("score", "anchor")
    }

    state = _ready_state()
    result = _apply(
        state, envelopes, hashes,
        common_bias=0.01, anchor_map_hash=anchor_map_hash,
        source_snapshots_by_envelope=snapshots, require_source_bytes=True,
    )

    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    assert result["common_bias_receipt_verification"]["denominator"]["valid"] == 1
    assert state.status["statistical"] == "draft"
    assert result["physical_score"] is None


def test_snapshot_common_bias_replays_all_signed_branch_intervals(tmp_path):
    envelopes, hashes = _envelopes()
    paths, anchor_map_hash = _materialize_source_bytes(tmp_path, envelopes, hashes)
    _rewrite_common_bias_pair(
        tmp_path, paths, hashes, envelopes, anchor_map_hash,
        bound=0.01, branch_bound=0.02,
    )
    snapshots = {
        route: capture_source_snapshot(tmp_path, hashes[route], paths[route])
        for route in ("score", "anchor")
    }

    result = _apply(
        _ready_state(), envelopes, hashes,
        common_bias=0.01, anchor_map_hash=anchor_map_hash,
        source_snapshots_by_envelope=snapshots, require_source_bytes=True,
    )

    assert result["status"] == "ABSTAIN_PION_COMMON_BIAS_RECEIPT"
    assert any("understates the replayed branch envelope" in reason
               for reason in result["reasons"])
    assert result["common_bias_receipt_verification"]["branch_count"] == 1
    assert result["common_bias_receipt_verification"]["computed_C_over_R_exact"] == "1/50"
    assert result["physical_score"] is None


def test_source_root_and_snapshot_routes_abstain_on_the_same_bias_claim(tmp_path):
    envelopes, hashes = _envelopes()
    paths, anchor_map_hash = _materialize_source_bytes(tmp_path, envelopes, hashes)
    _rewrite_common_bias_pair(
        tmp_path, paths, hashes, envelopes, anchor_map_hash, bound=0.005,
    )
    snapshots = {
        route: capture_source_snapshot(tmp_path, hashes[route], paths[route])
        for route in ("score", "anchor")
    }

    source_root_state = _ready_state()
    source_root_result = _apply(
        source_root_state, copy.deepcopy(envelopes), copy.deepcopy(hashes),
        common_bias=0.01, anchor_map_hash=anchor_map_hash,
        source_root=tmp_path, source_paths_by_envelope=paths, require_source_bytes=True,
    )
    snapshot_state = _ready_state()
    snapshot_result = _apply(
        snapshot_state, copy.deepcopy(envelopes), copy.deepcopy(hashes),
        common_bias=0.01, anchor_map_hash=anchor_map_hash,
        source_snapshots_by_envelope=snapshots, require_source_bytes=True,
    )

    for result, state in ((source_root_result, source_root_state),
                          (snapshot_result, snapshot_state)):
        assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
        assert result["common_bias_receipt_verification"]["denominator"]["valid"] == 1
        assert state.status["statistical"] == "draft"
        assert result["physical_score"] is None


def test_snapshot_common_bias_receipt_preserves_decimal_precision_at_frozen_cap(tmp_path):
    envelopes, hashes = _envelopes()
    paths, anchor_map_hash = _materialize_source_bytes(tmp_path, envelopes, hashes)
    receipt_path = tmp_path / paths["anchor"]["common_bias_receipt"]
    payload = _common_bias_receipt_bytes(anchor_map_hash, bound=0.01)
    payload = payload.replace(
        b'"bound_over_R":0.01',
        b'"bound_over_R":0.010000000000000000001',
    )
    receipt_path.write_bytes(payload)
    digest = hashlib.sha256(payload).hexdigest()
    hashes["anchor"]["common_bias_receipt"] = digest
    envelopes["anchor"]["source_hashes"]["common_bias_receipt"] = digest
    snapshots = {
        route: capture_source_snapshot(tmp_path, hashes[route], paths[route])
        for route in ("score", "anchor")
    }

    result = _apply(
        _ready_state(), envelopes, hashes,
        common_bias=0.01, anchor_map_hash=anchor_map_hash,
        source_snapshots_by_envelope=snapshots, require_source_bytes=True,
    )

    assert result["status"] == "ABSTAIN_PION_COMMON_BIAS_RECEIPT"
    assert any("captured common-bias receipt bound_over_R exceeds" in reason
               for reason in result["reasons"])
    assert result["physical_score"] is None


@pytest.mark.parametrize(("override", "coverage_ids", "reason"), [
    ({"target_reference_sha256": H[13]}, None, "reference"),
    ({"branch_coverage_receipt_sha256": H[13]}, None, "branch coverage digest"),
    ({}, ["different-feasible-branch"], "branch_ids do not match"),
])
def test_snapshot_common_bias_receipt_must_bind_captured_sources(
    tmp_path, override, coverage_ids, reason,
):
    envelopes, hashes = _envelopes()
    paths, anchor_map_hash = _materialize_source_bytes(tmp_path, envelopes, hashes)
    receipt_path = tmp_path / paths["anchor"]["common_bias_receipt"]
    _rewrite_common_bias_pair(
        tmp_path, paths, hashes, envelopes, anchor_map_hash,
        coverage_ids=coverage_ids,
    )
    document = json.loads(receipt_path.read_bytes())
    receipt_path.write_bytes(json.dumps({**document, **override}).encode())
    digest = hashlib.sha256(receipt_path.read_bytes()).hexdigest()
    hashes["anchor"]["common_bias_receipt"] = digest
    envelopes["anchor"]["source_hashes"]["common_bias_receipt"] = digest
    snapshots = {
        route: capture_source_snapshot(tmp_path, hashes[route], paths[route])
        for route in ("score", "anchor")
    }

    result = _apply(
        _ready_state(), envelopes, hashes,
        anchor_map_hash=anchor_map_hash,
        source_snapshots_by_envelope=snapshots, require_source_bytes=True,
    )

    assert result["status"] == "ABSTAIN_PION_COMMON_BIAS_RECEIPT"
    assert any(reason in message for message in result["reasons"])
    assert result["common_bias_receipt_verification"]["denominator"]["failed"] == 1


def test_snapshot_common_bias_receipt_rejects_duplicate_json_keys(tmp_path):
    envelopes, hashes = _envelopes()
    paths, anchor_map_hash = _materialize_source_bytes(tmp_path, envelopes, hashes)
    receipt_path = tmp_path / paths["anchor"]["common_bias_receipt"]
    payload = _common_bias_receipt_bytes(anchor_map_hash).decode()
    payload = payload.replace('"bound_over_R":0.01', '"bound_over_R":0.01,"bound_over_R":0.0')
    receipt_path.write_text(payload)
    digest = hashlib.sha256(receipt_path.read_bytes()).hexdigest()
    hashes["anchor"]["common_bias_receipt"] = digest
    envelopes["anchor"]["source_hashes"]["common_bias_receipt"] = digest
    snapshots = {
        route: capture_source_snapshot(tmp_path, hashes[route], paths[route])
        for route in ("score", "anchor")
    }

    result = _apply(
        _ready_state(), envelopes, hashes,
        anchor_map_hash=anchor_map_hash,
        source_snapshots_by_envelope=snapshots, require_source_bytes=True,
    )

    assert result["status"] == "ABSTAIN_PION_COMMON_BIAS_RECEIPT"
    assert any("duplicate JSON key: bound_over_R" in reason for reason in result["reasons"])
    assert result["source_verification"]["denominator"] == {
        "unit": "source_file", "planned": 17, "valid": 17,
        "failed": 0, "abstained": 0, "not_run": 0,
    }
    assert result["common_bias_receipt_verification"]["denominator"]["failed"] == 1
    assert result["physical_score"] is None


def test_production_intake_replays_both_routes_and_rejects_crossed_lineage(tmp_path):
    from io import BytesIO
    import numpy as np
    from tasks.pion_projection.production_source_reader import (
        _e_member_table, read_pion_production_snapshot,
    )
    from tasks.pion_projection.anchor_scalar_reader import (
        MAP_HASH, MAP_ID, SCALAR_MAP_ROUNDING_ABS_UPPER,
        SCALAR_RATIO_ROUNDING_ABS_UPPER,
    )

    sources = {}
    def put(name, value):
        data = value if isinstance(value, bytes) else json.dumps(value).encode()
        (tmp_path / name).write_bytes(data)
        sources[name] = hashlib.sha256(data).hexdigest()
        return sources[name]

    protocol = selected_protocol()
    n = protocol["anchor_design"]["planned_anchor_units"]
    ids = list(range(8, 8 + n))
    blocks = [str(i) for i in ids]
    edges = {"configuration_ids": ids, "trajectory_ids": ids}
    time = np.arange(16)
    distance = np.minimum(time, 16 - time)
    pp_row = np.exp(-1.5 * distance) + np.exp(-1.5 * (16 - distance))
    pp_data = np.broadcast_to(pp_row, (n, 3, 16)).copy()
    a4p_data = np.ones((n, 16))
    data = BytesIO()
    np.savez(data, **edges, schema="optimize-d04-raw-correlators-v1",
             pp=pp_data, a4p=a4p_data)
    raw = {"source_sha256": put("e_correlators", data.getvalue()), "scope": "all E rows"}
    plan_value = {**edges, "schema": "pion-production-plan-v1",
        "split": "open candidate-blind E calibration", "protocol_id": protocol["protocol_id"],
        "ensemble": protocol["target"]["ensemble"], "channels": protocol["reference_fit"]["channels"],
        "folding": protocol["reference_fit"]["folding"], "temporal_boundary": "periodic",
        "pp_order": protocol["reference_fit"]["channels"][:3],
        "dimension_order": "configuration,channel,time",
        "score_chain_id": "S", "anchor_chain_id": "E", "target_law_id": "pi", "score_block_ids": blocks}
    plan = put("run_spec", plan_value)
    def canonical_hash(value):
        return hashlib.sha256(json.dumps(
            value, sort_keys=True, separators=(",", ":"),
        ).encode()).hexdigest()

    fit_output = b"fixture fitted reference"
    ref = put("reference_claim", {
        "schema": "pion-reference-fit-inputs-v1",
        "run_spec_sha256": plan, "e_correlators_sha256": raw["source_sha256"],
        "reference_fit_sha256": canonical_hash(protocol["reference_fit"]),
        "fit_output_sha256": put("reference_fit_output", fit_output),
    })
    member_table = _e_member_table(
        plan_value, raw["source_sha256"], np.asarray(ids), np.asarray(ids), pp_data, a4p_data,
    )
    root = put("e_root", {"schema": "pion-production-e-root-v1", "run_spec_sha256": plan,
        "reference_claim_sha256": ref, "reference_members": raw, "anchor_members": raw,
        "member_table": member_table})
    marginal = put("score_marginal_tv", {"schema": "pion.per-block-tv-bounds-source.v1",
        "scope": "each_scored_block_marginal", "target_law_id": "pi", "burn_in_blocks": 8,
        "ordered_block_ids": blocks, "tv_upper_bounds": [0.001] * n})
    for role, chain, steps in (("anchor", "E", ids), ("score", "S", list(range(40, 40 + 5*n)))):
        lineage = put(role + "_lineage", {"schema": "pion-production-lineage-v1", "route": role,
            "e_root_sha256": root, "chain_id": chain, "target_law_id": "pi", "block_ids": blocks,
            "clock": "updater transitions including rejections", "saved_transition_steps": steps,
            "transition_step_before_burn_in": 0, "save_stride": 1,
            "updater_sha256": put(role + "_updater", b"fixture updater")})
        coverage = {"schema": "pion-production-path-coverage-v1", "lineage_sha256": lineage,
            "event_scope": "whole predeclared scored path including selection",
            "theorem_sha256": put(role + "_coverage_proof", b"fixture coverage theorem"),
            "initial_law_sha256": put(role + "_initial_law", b"fixture initial law"),
            "burn_in_units": 8, "path_tv_upper": ".001", "gamma_ps_lower": ".2",
            "stationary_event_size": ".009" if role == "anchor" else ".039"}
        if role == "score":
            coverage["marginal_tv_sha256"] = marginal
        put(role + "_coverage", coverage)
    target = {"schema": "pion-production-target-v1", "e_root_sha256": root,
        "units": protocol["target"]["units"], "target": protocol["target"]["observable"],
        "scope": "all feasible spectral branches", "anchor_coverage_sha256": sources["anchor_coverage"],
        "route": "direct_physical_A_star", "projection_miss_upper": "0",
        "branch_intervals": {"weak": ["0.21", "0.4"], "other": ["0.5", "0.6"]}}
    direct_proof = {
        "schema": "pion-direct-target-projection-proof-v1", "quantity": "m_star",
        "e_root_sha256": root, "target_law_id": "pi",
        "anchor_coverage_sha256": sources["anchor_coverage"],
        "branch_intervals_sha256": canonical_hash(target["branch_intervals"]),
        "common_event_id": "joint-E-projection", "projection_miss_upper": "0",
        "math_proof_sha256": put("target_math_proof", b"fixture spectral-coverage argument"),
    }
    target["branch_coverage_proof_sha256"] = put("target_proof", direct_proof)

    def replay():
        put("target_receipt", target)
        snap = capture_source_snapshot(tmp_path, sources, {k: k for k in sources})
        return read_pion_production_snapshot(snap, expected_e_root_sha256=root,
                                             expected_reference_sha256=ref, expected_run_spec_sha256=plan,
                                             expected_scalar_map_id=MAP_ID,
                                             expected_scalar_map_sha256=MAP_HASH)

    result = replay()
    assert result["interval_hull"] == ["21/100", "3/5"] and result["coverage_authenticated"] is False
    assert result["target_receipt_sha256"] == sources["target_receipt"]
    put("reference_fit_output", b"different E fit")
    assert "upstream reference claim" in replay()["reason"]
    put("reference_fit_output", fit_output)
    original_law = (tmp_path / "score_initial_law").read_bytes()
    original_coverage = coverage.copy()
    put("score_coverage", {**coverage, "initial_law_sha256": put("score_initial_law", b"")})
    assert "score_initial_law: empty source file" in replay()["reason"]
    put("score_initial_law", original_law)
    put("score_coverage", original_coverage)
    weak_branch = target["branch_intervals"].pop("weak")
    assert "target proof does not bind" in replay()["reason"]
    target["branch_intervals"]["weak"] = weak_branch
    target["branch_coverage_proof_sha256"] = put("target_proof", {
        **direct_proof, "projection_miss_upper": "0.001",
    })
    assert "projection miss understates" in replay()["reason"]
    scalar_map = json.dumps({
        "schema": MAP_ID,
        "formula": "acosh(r), r=(0.5*C_fold(3)+0.5*C_fold(5))/C_fold(4)",
        "ratio_evaluation": "exact dyadic average/division; one nearest-binary64 conversion",
        "ratio_rounding_abs_upper_hex": SCALAR_RATIO_ROUNDING_ABS_UPPER.hex(),
        "acosh_evaluation": "100-digit Decimal enclosure midpoint rounded to binary64",
        "scalar_map_rounding_abs_upper_hex": SCALAR_MAP_ROUNDING_ABS_UPPER.hex(),
        "fold": "0.5*(C(t)+C(T-t))",
        "temporal_extent": 16,
        "map_time": 4,
        "support": [0.1, 3.0],
        "invalid_policy": "ABSTAIN; no clipping or state dropping",
    }, sort_keys=True, separators=(",", ":")).encode()
    assert hashlib.sha256(scalar_map).hexdigest() == MAP_HASH
    scalar_map_hash = put("scalar_map", scalar_map)
    domain_proof_hash = put("scalar_map_domain_proof", b"fixture pi-a.s. scalar-map domain proof")
    domain_receipt = {
        "schema": "pion-scalar-map-domain-receipt-v1",
        "e_root_sha256": root,
        "target_law_id": "pi",
        "scalar_map_id": MAP_ID,
        "scalar_map_sha256": scalar_map_hash,
        "domain_claim": "pi_almost_sure_defined",
        "invalid_state_mass_upper_exact": "0",
        "support_exact": ["1/10", "3"],
        "domain_proof_sha256": domain_proof_hash,
    }
    domain_receipt_hash = put("scalar_map_domain_receipt", domain_receipt)
    target.update(route="surrogate_signed_difference", scalar_map_sha256=scalar_map_hash,
                  scalar_map_domain_receipt_sha256=domain_receipt_hash,
                  branch_quantity="ideal_acosh_of_shared_binary64_ratio_minus_m_star",
                  bound_over_R=".01", branch_intervals={"weak": ["-.0289", ".01"]})
    math_proof_hash = put("target_math_proof", b"fixture common target bridge proof")
    target_proof = {
        "schema": "pion-surrogate-target-bridge-proof-v2",
        "anchor_coverage_sha256": sources["anchor_coverage"],
        "projection_miss_upper": "0",
        "e_root_sha256": root,
        "target_law_id": "pi",
        "quantity": "E_pi[ideal_acosh(r)]-m_star",
        "scalar_map_sha256": scalar_map_hash,
        "scalar_map_domain_receipt_sha256": domain_receipt_hash,
        "branch_intervals_sha256": canonical_hash(target["branch_intervals"]),
        "common_event_id": "same-E-root-all-branches-v1",
        "bound_over_R_exact": ".01",
        "math_proof_sha256": math_proof_hash,
    }
    target["branch_coverage_proof_sha256"] = put("target_proof", target_proof)
    surrogate = replay()
    assert surrogate["status"] == "STRUCTURALLY_REPLAYED_NOT_CERTIFIED", surrogate.get("reason")
    assert Fraction(surrogate["common_bias_over_R"]) < Fraction(1, 100)
    assert Fraction(surrogate["branch_intervals"]["weak"][0]) == (
        Fraction("-.0289") - Fraction.from_float(SCALAR_MAP_ROUNDING_ABS_UPPER)
    )
    assert surrogate["scalar_mean_box"]["denominator"] == {
        "planned": n, "valid": n, "failed": 0, "abstained": 0,
    }
    assert surrogate["scalar_mean_box"]["interval"][0] < 1.5 < surrogate["scalar_mean_box"]["interval"][1]
    scalar_interval = [Fraction.from_float(value)
                       for value in surrogate["scalar_mean_box"]["interval"]]
    scalar_error = Fraction.from_float(SCALAR_MAP_ROUNDING_ABS_UPPER)
    assert [Fraction(value) for value in surrogate["surrogate_mass_intervals"]["weak"]] == [
        scalar_interval[0] - Fraction(1, 100) - scalar_error,
        scalar_interval[1] + Fraction(289, 10000) + scalar_error,
    ]
    assert surrogate["interval_hull"] == surrogate["surrogate_mass_intervals"]["weak"]
    assert surrogate["target_set_receipt_sha256"] != surrogate["target_receipt_sha256"]
    assert surrogate["scalar_map_domain"]["source_claim_authenticated"] is False
    assert surrogate["surrogate_target_proof"]["source_claim_authenticated"] is False
    wrong_domain = {**domain_receipt, "target_law_id": "different-target-law"}
    wrong_domain_hash = put("scalar_map_domain_receipt", wrong_domain)
    target["scalar_map_domain_receipt_sha256"] = wrong_domain_hash
    target_proof["scalar_map_domain_receipt_sha256"] = wrong_domain_hash
    target["branch_coverage_proof_sha256"] = put("target_proof", target_proof)
    assert "map-domain receipt must bind" in replay()["reason"]
    put("scalar_map_domain_receipt", domain_receipt)
    target["scalar_map_domain_receipt_sha256"] = domain_receipt_hash
    target["branch_coverage_proof_sha256"] = put("target_proof", {
        **target_proof, "scalar_map_domain_receipt_sha256": domain_receipt_hash,
    })
    target["branch_quantity"] = "m_star_minus_anchor_scalar"
    assert "ideal shared-ratio map minus physical m_star" in replay()["reason"]
    target["branch_quantity"] = "ideal_acosh_of_shared_binary64_ratio_minus_m_star"
    coverage["lineage_sha256"] = sources["anchor_lineage"]
    put("score_coverage", coverage)
    assert "coverage proof binding mismatch" in replay()["reason"]

    # Replay a stride-three updater clock, with a nonzero origin and partial m-periods.
    lineage_doc = json.loads((tmp_path / "score_lineage").read_text())
    lineage_doc.update(transition_step_before_burn_in=7, save_stride=3,
                       saved_transition_steps=list(range(127, 127 + 15*n, 3)))
    lineage = put("score_lineage", lineage_doc)
    proof = {"schema": "pion-updater-doeblin-minorization-v1", "clock": lineage_doc["clock"],
             "lineage_sha256": lineage, "updater_sha256": sources["score_updater"],
             "theorem_sha256": sources["score_coverage_proof"],
             "initial_law_sha256": sources["score_initial_law"],
             "m": 4, "epsilon": "1/2", "initial_tv_upper": "1/4", "j": 2}
    coverage.update(schema="pion-production-path-coverage-v2-doeblin", lineage_sha256=lineage,
                    minorization_sha256=put("score_minorization", proof))
    del coverage["marginal_tv_sha256"]
    del sources["score_marginal_tv"]
    put("score_coverage", coverage)
    derived = replay()
    assert derived["status"] == "STRUCTURALLY_REPLAYED_NOT_CERTIFIED", derived.get("reason")
    path = derived["paths"]["score"]
    assert Fraction(path["derived_gamma_ps_lower"]) == Fraction(15, 32)
    assert Fraction(path["derived_path_tv_upper"]) == Fraction(1, 2**32)
    assert path["minorization_sha256"] == sources["score_minorization"]
    bounds = derived["ordered_score_marginal_tv_upper_bounds"]
    assert len(bounds) == n and bounds[:2] == [2**-32, 2**-35]
    assert bounds[-1] == np.nextafter(0., 1.)
    assert derived["ordered_score_marginal_tv_sha256"] == sources["score_coverage"]
    put("score_coverage", {**coverage, "gamma_ps_lower": "1/2"})
    assert "stronger than the minorization replay" in replay()["reason"]
    put("score_coverage", {**coverage, "path_tv_upper": "0"})
    assert "stronger than the minorization replay" in replay()["reason"]
    coverage["minorization_sha256"] = put(
        "score_minorization", {**proof, "lineage_sha256": sources["anchor_lineage"]},
    )
    put("score_coverage", coverage)
    assert "minorization proof/source binding mismatch" in replay()["reason"]

    # An exact rational certificate on the frozen gamma=1/5 boundary must pass.
    boundary_lineage_doc = {
        **lineage_doc,
        "save_stride": 1,
        "saved_transition_steps": list(range(127, 127 + 5 * n)),
    }
    boundary_lineage = put("score_lineage", boundary_lineage_doc)
    boundary_proof = {
        **proof,
        "lineage_sha256": boundary_lineage,
        "m": 1,
        "epsilon": "1/5",
        "j": 1,
    }
    boundary_coverage = {
        **coverage,
        "lineage_sha256": boundary_lineage,
        "gamma_ps_lower": "1/5",
        "path_tv_upper": "0.001",
        "minorization_sha256": put("score_minorization", boundary_proof),
    }
    put("score_coverage", boundary_coverage)
    boundary_result = replay()
    assert boundary_result["status"] == "STRUCTURALLY_REPLAYED_NOT_CERTIFIED"
    assert Fraction(boundary_result["paths"]["score"]["derived_gamma_ps_lower"]) == Fraction(1, 5)


def test_pion_e_reader_rejects_float_values_wider_than_binary64():
    from io import BytesIO

    import numpy as np
    from tasks.pion_projection.production_source_reader import _read_e_rows

    if np.dtype(np.longdouble).itemsize <= 8:
        pytest.skip("platform longdouble is not wider than binary64")
    payload = BytesIO()
    np.savez(
        payload,
        schema=np.asarray("optimize-d04-raw-correlators-v1"),
        configuration_ids=np.asarray([1], dtype=np.int64),
        trajectory_ids=np.asarray([10], dtype=np.int64),
        pp=np.full((1, 3, 16), 0.5, dtype=np.longdouble),
        a4p=np.full((1, 16), 0.25, dtype=np.longdouble),
    )
    raw = payload.getvalue()

    class Snapshot:
        @staticmethod
        def read_bytes(source_name):
            assert source_name == "e_correlators"
            return raw

    with pytest.raises(ValueError, match="widening to binary64 must be exact"):
        _read_e_rows(
            Snapshot(),
            {"configuration_ids": [1], "trajectory_ids": [10]},
            1, None, hashlib.sha256(raw).hexdigest(),
        )


def test_score_prediction_reader_preserves_failure_and_unresolved_denominators(tmp_path):
    from io import BytesIO
    import numpy as np
    from tasks.pion_projection.production_source_reader import (
        read_pion_score_prediction_table,
    )

    protocol = selected_protocol()
    block_ids = ["b0", "b1", "b2"]
    comparison_ids = protocol["comparison_family"]["ids"]
    outcomes = np.full((3, 3), "success", dtype="U24")
    outcomes[1, 0] = "authenticated_failure"
    reference = np.full((3, 3), 2.0, dtype=np.float64)
    candidate = np.full((3, 3), 1.0, dtype=np.float64)
    reference[1, 0] = candidate[1, 0] = np.nan

    def capture(statuses):
        content = BytesIO()
        np.savez(
            content, schema="pion-production-score-table-v1",
            e_root_sha256=H[20], run_spec_sha256=H[21],
            score_map_sha256=score_map_sha256(),
            candidate_artifact_sha256=H[14],
            block_ids=np.asarray(block_ids),
            comparison_ids=np.asarray(comparison_ids),
            reference_values=reference, candidate_values=candidate,
            outcomes=statuses,
        )
        raw = content.getvalue()
        (tmp_path / "score-predictions.npz").write_bytes(raw)
        return capture_source_snapshot(
            tmp_path,
            {"score_predictions": hashlib.sha256(raw).hexdigest()},
            {"score_predictions": "score-predictions.npz"},
        )

    kwargs = dict(
        expected_e_root_sha256=H[20], expected_run_spec_sha256=H[21],
        expected_score_map_sha256=score_map_sha256(),
        expected_candidate_artifact_sha256=H[14],
        expected_ordered_block_ids=block_ids,
    )
    valid = read_pion_score_prediction_table(capture(outcomes), **kwargs)
    assert valid["status"] == "STRUCTURALLY_REPLAYED_NOT_AUTHENTICATED"
    assert valid["failure_authority_authenticated"] is False
    assert valid["comparison_denominators"][comparison_ids[0]] == {
        "planned": 3, "valid": 2, "failed": 1, "unresolved": 0,
    }
    assert not bool(valid["valid_blocks"][1, 0])
    assert bool(valid["failure_blocks"][1, 0])

    expected_candidate_digest = kwargs["expected_candidate_artifact_sha256"]
    kwargs["expected_candidate_artifact_sha256"] = H[13]
    wrong_candidate = read_pion_score_prediction_table(capture(outcomes), **kwargs)
    assert wrong_candidate["status"] == "ABSTAIN_PION_SCORE_TABLE"
    assert "validated operator artifact" in wrong_candidate["reason"]
    kwargs["expected_candidate_artifact_sha256"] = expected_candidate_digest

    candidate[0, 2] = 1.25
    inconsistent = read_pion_score_prediction_table(capture(outcomes), **kwargs)
    assert inconsistent["status"] == "ABSTAIN_PION_SCORE_TABLE"
    assert "inconsistent candidate predictions" in inconsistent["reason"]
    candidate[0, 2] = 1.0

    unresolved = outcomes.copy()
    unresolved[2, 1] = "unresolved"
    unresolved_reference = reference.copy()
    unresolved_candidate = candidate.copy()
    unresolved_reference[2, 1] = unresolved_candidate[2, 1] = np.nan
    reference[:] = unresolved_reference
    candidate[:] = unresolved_candidate
    result = read_pion_score_prediction_table(capture(unresolved), **kwargs)
    assert result["status"] == "ABSTAIN_PION_SCORE_TABLE_UNRESOLVED"
    assert result["comparison_denominators"][comparison_ids[1]]["unresolved"] == 1


@pytest.mark.parametrize(
    "target_route",
    ["direct_physical_A_star", "surrogate_signed_difference"],
)
def test_physical_target_routes_run_source_bound_iut(tmp_path, monkeypatch, target_route):
    import numpy as np
    from tasks.pion_projection import evidence_adapter as adapter

    envelopes, hashes = _envelopes(score_gamma=1, anchor_gamma=1)
    hashes["score"]["score_predictions"] = H[20]
    envelopes["score"]["source_hashes"]["score_predictions"] = H[20]
    hashes["anchor"].pop("score_anchor_independence_receipt")
    envelopes["anchor"]["source_hashes"].pop("score_anchor_independence_receipt")
    paths, anchor_map_hash = _materialize_source_bytes(tmp_path, envelopes, hashes)
    coverage_bytes = (tmp_path / paths["anchor"]["coverage_receipt"]).read_bytes()
    initial_tv_path = tmp_path / paths["anchor"]["initial_law_tv_receipt"]
    initial_tv_path.write_bytes(coverage_bytes)
    coverage_digest = hashlib.sha256(coverage_bytes).hexdigest()
    hashes["anchor"]["initial_law_tv_receipt"] = coverage_digest
    envelopes["anchor"]["source_hashes"]["initial_law_tv_receipt"] = coverage_digest
    protocol = selected_protocol()
    n = protocol["dependence_design"]["planned_scored_blocks"]
    comparison_ids = protocol["comparison_family"]["ids"]
    block_ids = [f"block-{index:04d}" for index in range(n)]
    predicted = {
        "status": "STRUCTURALLY_REPLAYED_NOT_AUTHENTICATED",
        "failure_authority_authenticated": False,
        "comparison_denominators": {
            item: {"planned": n, "valid": n, "failed": 0, "unresolved": 0}
            for item in comparison_ids
        },
        "comparison_ids": comparison_ids,
        "block_ids": block_ids,
        "reference_values": np.full((n, 3), 3.0),
        "candidate_values": np.full((n, 3), 1.55),
        "valid_blocks": np.ones((n, 3), dtype=bool),
        "failure_blocks": np.zeros((n, 3), dtype=bool),
    }
    proof_hash = H[23]
    difference_intervals = {"all-feasible-branches": ["-29/1000", "29/1000"]}
    target_set_hash = H[28] if target_route == "direct_physical_A_star" else H[25]
    monkeypatch.setattr(
        adapter, "read_pion_production_snapshot",
        lambda *args, **kwargs: {
            "status": "STRUCTURALLY_REPLAYED_NOT_CERTIFIED",
            "certified": False, "physical_score": None,
            "target_route": target_route,
            "target_proof_sha256": proof_hash,
            "target_receipt_sha256": H[28],
            "target_set_receipt_sha256": target_set_hash,
            "target_coverage_miss_upper": "0",
            "interval_hull": ["1.54", "1.56"],
            "common_bias_over_R": "1/100",
            "branch_intervals": difference_intervals,
            "run_spec_sha256": H[22],
            "e_root_sha256": H[24],
            "ordered_score_block_ids": block_ids,
            "ordered_score_marginal_tv_upper_bounds": [0.0] * n,
            "paths": {
                "score": {
                    "chain_id": "score-chain",
                    "gamma_ps_lower": "1",
                    "path_tv_upper": "0.001",
                    "adjusted_event_size": "0.04",
                    "burn_in_units": 8,
                    "burn_in_unit": "length-5 saved-configuration macroblock",
                    "lineage_sha256": hashes["score"]["block_chain_receipt"],
                    "coverage_proof_sha256": hashes["score"]["gamma_ps_receipt"],
                    "coverage_sha256": hashes["score"]["initial_law_tv_receipt"],
                    "initial_law_sha256": H[27],
                },
                "anchor": {
                    "chain_id": "anchor-chain",
                    "gamma_ps_lower": "1",
                    "path_tv_upper": "0.001",
                    "adjusted_event_size": "0.01",
                    "burn_in_units": 8,
                    "burn_in_unit": "saved gauge-configuration state",
                    "lineage_sha256": hashes["anchor"]["anchor_chain_receipt"],
                    "coverage_proof_sha256": hashes["anchor"]["gamma_ps_receipt"],
                    "coverage_sha256": hashes["anchor"]["initial_law_tv_receipt"],
                    "initial_law_sha256": H[27],
                },
            },
        },
    )
    def read_table(*args, **kwargs):
        assert kwargs["expected_candidate_artifact_sha256"] == H[14]
        return predicted

    monkeypatch.setattr(adapter, "read_pion_score_prediction_table", read_table)
    result = _apply(
        _ready_state(), envelopes, hashes,
        anchor_map_hash=anchor_map_hash,
        common_bias=0.01 if target_route == "surrogate_signed_difference" else None,
        source_root=tmp_path,
        source_paths_by_envelope=paths,
        require_source_bytes=True,
        source_byte_mode="production",
        expected_e_root_sha256=H[24],
        expected_run_spec_sha256=H[22],
    )
    assert result["status"] == "DRAFT_PENDING_TASK_VALIDATION"
    decision = result["production_target_iut"]
    assert decision["schema"] == "pion-bounded-block-risk-pointwise-iut-v3"
    assert decision["status"] == "CONDITIONAL_IUT_JOINT_PASS"
    assert decision["source_score_event_bound"] == "1/25"
    assert decision["target_receipt_sha256"] == H[28]
    assert decision["target_set_coverage_receipt_sha256"] == target_set_hash
    assert decision["target_proof_sha256"] == proof_hash
    assert decision["target_bridge"] == target_route
    assert decision["common_bias_bound_over_R_applied"] == (
        target_route == "surrogate_signed_difference"
    )
    assert len(decision["comparisons"]) == 3
    assert all(len(row["target_interval_endpoint_tests"]) == 2
               for row in decision["comparisons"])
    assert decision["certified"] is False
    assert decision["physical_score"] is None
    if target_route == "surrogate_signed_difference":
        assert result["common_bias_receipt_verification"]["status"] == (
            "branch_arithmetic_replayed_not_certified"
        )

    mismatched = copy.deepcopy(envelopes)
    mismatched["score"]["chain"]["chain_id"] = "wrong-score-chain"
    rejected = _apply(
        _ready_state(), mismatched, hashes,
        anchor_map_hash=anchor_map_hash,
        common_bias=None,
        source_root=tmp_path,
        source_paths_by_envelope=paths,
        require_source_bytes=True,
        source_byte_mode="production",
        expected_e_root_sha256=H[24],
        expected_run_spec_sha256=H[22],
    )
    assert rejected["status"] == "ABSTAIN_PION_PRODUCTION_STATISTICAL_GATE"
    assert any("score: envelope chain ID differs" in reason
               for reason in rejected["reasons"])
