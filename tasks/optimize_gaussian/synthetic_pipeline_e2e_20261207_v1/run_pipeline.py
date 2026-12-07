"""Fixed-seed synthetic D04/D06 three-arm and D11 arithmetic rehearsal."""
from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from io import BytesIO
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from core.source_integrity import capture_source_snapshot
from tasks.optimize_gaussian.bounded_block_risk import ARMS, TIMES, bounded_block_risk_decision
from tasks.optimize_gaussian.d04_raw_reference import evaluate_d04_raw_snapshot
from tasks.optimize_gaussian.d06_reference_f0_union import union_box_reference_envelopes
from tasks.optimize_gaussian.paired_cost_accounting import ARMS as COST_ARMS, PHASES, SCHEMA as COST_SCHEMA, summarize_paired_cost_ledger
from tasks.optimize_gaussian.source_reader import SCHEMA as D06_SCHEMA, read_bounded_block_risk_snapshot
from tasks.optimize_gaussian.d11_runtime_arithmetic_contract import (
    d11_runtime_dag_sha256, verify_d11_runtime_arithmetic_receipt,
)
from tasks.optimize_gaussian.local_learned_smear_training_diagnostic import run as run_operator_mimic


ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent
SEED = 2026120702


def _load_test_fixture(name: str):
    path = ROOT / "tests" / name
    spec = importlib.util.spec_from_file_location(f"fixture_{path.stem}", path)
    module = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(module)
    return module


def _write_json(path: Path, value) -> None:
    def clean(item):
        if isinstance(item, np.ndarray):
            return clean(item.tolist())
        if isinstance(item, np.generic):
            return clean(item.item())
        if isinstance(item, Path):
            return str(item)
        if isinstance(item, dict):
            return {str(key): clean(child) for key, child in item.items()}
        if isinstance(item, (list, tuple)):
            return [clean(child) for child in item]
        if isinstance(item, float) and not math.isfinite(item):
            return None
        return item
    path.write_text(json.dumps(clean(value), indent=2, sort_keys=True,
                               allow_nan=False) + "\n")


def _sha_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _cost_ledger(ids: list[str], root_hash: str, seed_hash: str) -> dict:
    env = {
        "device": "cpu-synthetic",
        "precision": "float64",
        "thread_count": 1,
        "software_versions": "python-numpy-scipy-repository-fixture",
        "clock_policy": "synthetic-fixed-seconds-not-benchmarked",
    }
    arms = {}
    for arm_index, arm in enumerate(COST_ARMS):
        rows = []
        for i, block_id in enumerate(ids):
            failed = arm == "same_budget_SLSQP" and i == 5
            rows.append({
                "block_id": block_id,
                "status": "failed" if failed else "valid",
                "phase_seconds": {phase: (0.0002 * (arm_index + 1) if phase == "solve" else 0.0)
                                  for phase in PHASES},
                "calls": {"objective": 4 if not failed else 3, "gradient": 2 if arm_index == 0 else 0},
            })
        arms[arm] = {
            "arm_protocol_sha256": hashlib.sha256(arm.encode()).hexdigest(),
            "environment": env,
            "shared_phase_seconds": {phase: (0.01 if phase in {"setup", "training"} and arm_index == 0 else 0.0)
                                     for phase in PHASES},
            "shared_calls": {"objective": 0, "gradient": 0},
            "blocks": rows,
        }
    return {
        "schema": COST_SCHEMA,
        "planned_block_ids": ids,
        "input_manifest_sha256": root_hash,
        "seed_plan_sha256": seed_hash,
        "arms": arms,
    }


def main() -> None:
    if any(path.name != "run_pipeline.py" for path in OUT.iterdir()):
        raise FileExistsError(f"refusing to overwrite output files under {OUT}")
    rng = np.random.default_rng(SEED)

    # D04 captured synthetic E-chain bytes and strict six-variant raw reader.
    d04_dir = OUT / "d04_reference_source"
    d04_dir.mkdir()
    d04_fixture = _load_test_fixture("test_optimize_d04_raw_reference.py")
    d04_snapshot, config_ids, trajectory_ids, d04_npz = d04_fixture._capture(d04_dir)
    d04_result = evaluate_d04_raw_snapshot(d04_snapshot)
    main_fit = next(row for row in d04_result["fit_variants"]
                    if row.get("tmin") == 3 and row.get("nstates") == 2)

    # D06 score source reuses the D04 planned IDs and a fixed common synthetic
    # seed. A declared SLSQP failure stays paired and receives loss 1.
    n = len(config_ids)
    ids = [int(item) for item in config_ids]
    q = np.empty((n, len(ARMS), len(TIMES)), dtype=np.float64)
    centres = (1.35, 1.75, 1.85)
    for arm, centre in enumerate(centres):
        q[:, arm, :] = centre + rng.normal(0.0, 0.012, size=(n, len(TIMES)))
    failures = np.zeros((n, len(ARMS)), dtype=bool)
    failures[5, 1] = True
    q[5, 1, :] = np.nan
    score_dir = OUT / "d06_paired_score_source"
    score_dir.mkdir()
    buffer = BytesIO()
    np.savez_compressed(
        buffer,
        schema=np.asarray(D06_SCHEMA),
        split_id=np.asarray("D06-calibration-synthetic-open"),
        block_ids=np.asarray(ids, dtype=np.int64),
        arm_order=np.asarray(ARMS),
        times=np.asarray(TIMES, dtype=np.int64),
        q_by_block_arm_time=q,
        arm_failure_mask=failures,
    )
    d06_bytes = buffer.getvalue()
    (score_dir / "paired_scores.npz").write_bytes(d06_bytes)
    score_snapshot = capture_source_snapshot(
        score_dir, {"paired_scores": _sha_bytes(d06_bytes)},
        {"paired_scores": "paired_scores.npz"},
    )
    reader_result = read_bounded_block_risk_snapshot(
        score_snapshot,
        source_name="paired_scores",
        split_id="D06-calibration-synthetic-open",
        expected_block_ids=ids,
        gamma_ps_lower=1.0,
        tv_bound_after_burn_in=0.0,
        burn_in_blocks=0,
    )
    block_scores = np.asarray(reader_result["block_scores"], dtype=np.float64)
    risk_result = bounded_block_risk_decision(
        block_scores, method="empirical_bernstein", arm_failure_mask=failures,
    )

    # Frozen common f0 outer boxes are explicitly synthetic sensitivity boxes.
    # The D04 fit supplies the E-source context; the box coverage itself remains
    # a caller assumption and is not promoted to a confidence receipt.
    q_finite = np.where(np.isfinite(q), q, 1.0)
    f0_boxes = [np.tile(np.asarray([[0.98, 1.02]]), (len(TIMES), 1)),
                np.tile(np.asarray([[0.99, 1.01]]), (len(TIMES), 1))]
    f0_result = union_box_reference_envelopes(
        q_finite, f0_scale_boxes=f0_boxes, arm_failure_mask=failures,
    )
    batch_hash = hashlib.sha256((d04_npz + d06_bytes).hex().encode()).hexdigest()
    seed_hash = hashlib.sha256(f"{SEED}:d04=20261126".encode()).hexdigest()
    cost_ledger = _cost_ledger([str(value) for value in ids], batch_hash, seed_hash)
    cost_result = summarize_paired_cost_ledger(cost_ledger)
    _write_json(OUT / "paired_cost_ledger.json", cost_ledger)

    # Reuse the exact arithmetic regression fixture and capture the valid
    # receipt before its malformed/underreported variants are exercised.
    d11_fixture = _load_test_fixture("test_optimize_d11_operator_contract_audit.py")
    original_verify = d11_fixture.verify_d11_runtime_arithmetic_receipt
    captured = []
    def recording_verify(receipt, *args, **kwargs):
        if not captured:
            captured.append(json.loads(json.dumps(receipt)))
        return original_verify(receipt, *args, **kwargs)
    d11_fixture.verify_d11_runtime_arithmetic_receipt = recording_verify
    d11_fixture.test_d11_runtime_receipt_replays_exact_dag_and_rejects_finite_panel()
    d11_receipt = captured[0]
    d11_result = original_verify(d11_receipt)
    negative = json.loads(json.dumps(d11_receipt))
    negative["dag"]["output_node"] = []
    negative["dag"]["sha256"] = d11_runtime_dag_sha256(negative["dag"])
    d11_negative = original_verify(negative)
    d11_dir = OUT / "d11_exact_arithmetic"
    d11_dir.mkdir()
    _write_json(d11_dir / "synthetic_receipt.json", d11_receipt)
    _write_json(d11_dir / "replay.json", d11_result)
    _write_json(d11_dir / "malformed_output_node_replay.json", d11_negative)

    # Execute the existing same-call-budget three-arm learned/SLSQP/fixed degree-4
    # operator-mimic study with a fresh destination; its scope remains synthetic.
    operator_dir = OUT / "same_budget_operator_mimic"
    operator_result = run_operator_mimic(operator_dir, train_count=12, heldout_count=64)

    summary = {
        "schema": "optimize-synthetic-e2e-pipeline-v1",
        "classification": "SYNTHETIC / NOT PRODUCTION",
        "data_access": "existing fixed-seed synthetic D04/D11 fixtures plus generated D06 paired scores; no sealed or validation inputs",
        "seed": {"D04_fixture": 20261126, "D06_q_scores": SEED,
                 "operator_train": 20261203, "operator_heldout": 20261204},
        "D04": {
            "status": d04_result["status"],
            "planned_fits": d04_result["fit_denominator"],
            "configuration_count": d04_result["configuration_ids"]["count"],
            "reference_mass_main_variant": main_fit.get("reference_mass"),
            "physical_score": d04_result["physical_score"],
        },
        "D06": {
            "reader_status": reader_result["status"],
            "source_denominator": reader_result["source_denominator"],
            "paired_block_denominator": reader_result["block_denominator"],
            "assigned_arm_run_denominator": reader_result["assigned_arm_run_denominator"],
            "three_arm_failure_counts": risk_result.get("arm_failure_counts"),
            "bounded_block_risk_status": risk_result.get("status"),
            "empirical_risks": {
                ARMS[0]: risk_result.get("trainable_w", {}).get("empirical_risk"),
                **{arm: row.get("empirical_risk")
                   for arm, row in risk_result.get("comparisons", {}).items()},
            },
            "common_f0_union": {
                "box_count": f0_result["box_count"],
                "trainable_lower": f0_result["shared_reference_trainable_risk_lower"],
                "contrast_lowers": f0_result["shared_reference_contrast_lower"],
                "box_cover_is_caller_assertion": f0_result["box_cover_is_caller_assertion"],
            },
            "paired_cost_status": cost_result["status"],
            "paired_cost_ratios": cost_result["cost_ratios_to_trainable_W"],
            "paired_cost_denominators": cost_result["denominators"],
            "physical_score": None,
        },
        "D11": {
            "exact_arithmetic_status": d11_result["status"],
            "computed_dag_error_upper_bound_exact": d11_result.get("computed_dag_error_upper_bound_exact"),
            "malformed_negative_status": d11_negative["status"],
            "binary_dispatch_layout_fp_node_proofs": "not available; synthetic receipt claims only",
            "certified": False,
        },
        "operator_mimic": {
            "classification": operator_result["classification"],
            "arms": operator_result["arm_rows"],
            "call_budget": operator_result["protocol"]["objective_callback_budget_per_optimized_arm"],
        },
        "production_gates_closed": 0,
    }
    _write_json(OUT / "reader_results.json", {
        "D04": d04_result,
        "D06_reader": reader_result,
        "D06_bounded_block_risk": risk_result,
        "D06_common_f0_union": f0_result,
        "paired_cost": cost_result,
        "D11_exact_arithmetic": d11_result,
        "D11_negative": d11_negative,
    })
    _write_json(OUT / "summary.json", summary)

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6))
    names = ["learned-W", "same-budget SLSQP", "degree-4 Chebyshev"]
    risk_values = [
        float(risk_result.get("trainable_w", {}).get("empirical_risk", 0.0)),
        float(risk_result.get("comparisons", {}).get(ARMS[1], {}).get("empirical_risk", 0.0)),
        float(risk_result.get("comparisons", {}).get(ARMS[2], {}).get("empirical_risk", 0.0)),
    ]
    axes[0].bar(names, risk_values, color=["#4C78A8", "#F58518", "#54A24B"])
    axes[0].set_ylabel("synthetic mean bounded block risk")
    axes[0].set_title("D06 paired macroblocks; one failed SLSQP arm retained")
    axes[0].tick_params(axis="x", rotation=15)
    axes[0].grid(axis="y", alpha=0.2)
    lower = [f0_result["shared_reference_trainable_risk_lower"]]
    lower.extend(f0_result["shared_reference_contrast_lower"].values())
    axes[1].bar(["W denominator", "SLSQP contrast", "degree-4 contrast"], lower,
                color=["#4C78A8", "#F58518", "#54A24B"])
    axes[1].axhline(0.0, color="black", linewidth=0.8)
    axes[1].set_title("Synthetic common-f0 union-box lower envelopes")
    axes[1].tick_params(axis="x", rotation=15)
    axes[1].grid(axis="y", alpha=0.2)
    fig.suptitle("Optimize reader/reducer rehearsal — synthetic only")
    fig.tight_layout()
    fig.savefig(OUT / "paired_risk_and_f0.png", dpi=180)
    plt.close(fig)

    readme = f"""# Optimize synthetic source-reader and three-arm rehearsal

**SYNTHETIC / NOT PRODUCTION.** No sealed, validation, or holdout data was read. All source/test receipts are generated fixtures and do not close the production dependence, coverage, numerical, or runtime gates.

## Text flow

```text
fixed-seed synthetic D04 PP/A4P package -> immutable D04 reader -> six fit variants
same planned IDs + fixed-seed q[b, arm, t] -> D06 NPZ source reader
  -> preserve failure mask -> bounded block-risk reducer (W vs SLSQP and degree-4 Chebyshev)
  -> shared positive f0 outer-box reducer -> paired cost ledger
existing D11 arithmetic fixture -> exact DAG replay -> malformed output-node abstention
existing 160-call operator-mimic diagnostic -> learned-W / same-budget SLSQP / fixed degree-4 comparison
```

D04 fitted `{d04_result['fit_denominator']['valid']}` of `{d04_result['fit_denominator']['planned']}` variants on `{n}` synthetic configurations. The D06 source reader retained all `{n}` shared block IDs and one assigned solver failure (SLSQP); the bounded block-risk estimand scores that failure as loss 1 and keeps it paired. The common-f0 union contains `{f0_result['box_count']}` declared boxes, but their coverage is a caller assumption. The paired cost ledger closes structurally with a synthetic CPU environment. The independent operator-mimic report includes all three selected arms and a shared callback budget; its teacher/operator loss is a distinct synthetic diagnostic and must not be read as D06 QCD risk.

D11 replay returns `{d11_result['status']}` and rejects the malformed DAG output node as `{d11_negative['status']}`. This only replays rational arithmetic over synthetic declared proof bytes. It does not prove actual binary, dispatch, layout, floating-point state, node-local error, GPU or QUDA execution.

![Paired bounded risk and common-reference envelopes](paired_risk_and_f0.png)

See `summary.json`, `reader_results.json`, the raw source directories, `d11_exact_arithmetic/`, `same_budget_operator_mimic/`, `manifest.json`, and `artifact_hashes.json` for parameters, hashes and complete denominator accounting.
"""
    (OUT / "README.md").write_text(readme, encoding="utf-8")
    source_paths = [
        ROOT / "tasks/optimize_gaussian/source_reader.py",
        ROOT / "tasks/optimize_gaussian/bounded_block_risk.py",
        ROOT / "tasks/optimize_gaussian/d04_raw_reference.py",
        ROOT / "tasks/optimize_gaussian/d06_reference_f0_union.py",
        ROOT / "tasks/optimize_gaussian/paired_cost_accounting.py",
        ROOT / "tasks/optimize_gaussian/d11_runtime_arithmetic_contract.py",
        ROOT / "tasks/optimize_gaussian/local_learned_smear_training_diagnostic.py",
        ROOT / "tests/test_optimize_d04_raw_reference.py",
        ROOT / "tests/test_optimize_d11_operator_contract_audit.py",
        OUT / "run_pipeline.py",
    ]
    _write_json(OUT / "manifest.json", {
        **summary,
        "D04_raw_input_sha256": _sha_bytes(d04_npz),
        "D06_raw_input_sha256": _sha_bytes(d06_bytes),
        "source_hashes": {path.relative_to(ROOT).as_posix(): _sha(path) for path in source_paths},
        "synthetic_inputs": sorted(
            path.relative_to(OUT).as_posix() for path in OUT.rglob("*")
            if path.is_file() and path.name not in {"manifest.json", "artifact_hashes.json"}
        ),
    })
    _write_json(OUT / "artifact_hashes.json", {
        path.relative_to(OUT).as_posix(): _sha(path)
        for path in sorted(OUT.rglob("*")) if path.is_file() and path.name != "artifact_hashes.json"
    })


if __name__ == "__main__":
    main()
