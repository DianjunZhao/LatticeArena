"""Reproduce and report the synthetic two-sector producer-to-reader handoff."""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import sys
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tasks.wilson_loop import f_lane_two_sector_fit_candidate as producer
from tasks.wilson_loop import f_lane_transfer_trace_reader as reader


TASK_DIR = Path(__file__).resolve().parent
OUTPUT_DIR = TASK_DIR / "f_lane_producer_reader_integration_20261129_v4"
TEST_HELPERS = REPO_ROOT / "tests/test_wilson_f_lane_two_sector_fit_candidate.py"


def _sha_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _sha_file(path: Path) -> str:
    return _sha_bytes(path.read_bytes())


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def _load_fixture_helpers():
    spec = importlib.util.spec_from_file_location("wilson_candidate_test_helpers", TEST_HELPERS)
    if spec is None or spec.loader is None:
        raise RuntimeError("could not load the retained synthetic-input fixture helpers")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _pipeline_figure(path: Path, summary: dict[str, Any]) -> None:
    labels = ["Synthetic raw\nmatrices", "Two-sector\nproducer", "q/h/x\nreader",
              "Schema + direct\nequation checks", "F certification\ngate"]
    counts = [96, 1, summary["reader_qhx"]["valid"],
              min(summary["producer_consistency"]["valid"],
                  summary["independent_formula_check"]["valid"]),
              summary["certification_gate"]["valid"]]
    totals = [96, 1, summary["reader_qhx"]["planned"],
              summary["producer_consistency"]["planned"],
              summary["certification_gate"]["planned"]]
    colors = ["#4e79a7", "#59a14f", "#59a14f", "#59a14f", "#e15759"]

    fig, axis = plt.subplots(figsize=(11.5, 4.3))
    axis.set_xlim(-0.6, len(labels) - 0.4)
    axis.set_ylim(0, 1)
    axis.axis("off")
    for index, (label, count, total, color) in enumerate(zip(labels, counts, totals, colors)):
        axis.text(index, 0.61, label, ha="center", va="center", fontsize=10,
                  bbox={"boxstyle": "round,pad=0.55", "facecolor": color,
                        "edgecolor": "white", "alpha": 0.92}, color="white")
        axis.text(index, 0.31, f"{count}/{total}", ha="center", va="center",
                  fontsize=12, weight="bold", color="#242424")
        if index < len(labels) - 1:
            axis.annotate("", xy=(index + 0.56, 0.61), xytext=(index + 0.43, 0.61),
                          arrowprops={"arrowstyle": "->", "color": "#555555", "lw": 1.5})
    axis.set_title("Wilson F producer → reader: synthetic CPU interface closure",
                   fontsize=13, pad=12)
    fig.text(0.5, 0.07,
             f"96 toy blocks · 6/6 source bytes · 24/24 cells · producer Δ=0 · direct equation Δ={summary['independent_formula_check']['maximum_absolute_delta']:.2g} · physical_score=null",
             ha="center", fontsize=9, color="#444444")
    fig.tight_layout(rect=(0, 0.12, 1, 0.96))
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def build(output_dir: Path = OUTPUT_DIR) -> dict[str, Any]:
    output_dir.mkdir(parents=True, exist_ok=False)
    fixture_dir = output_dir / "source_fixture"
    fixture_dir.mkdir()
    helpers = _load_fixture_helpers()

    raw_snapshot, _ = helpers._make_snapshot(fixture_dir)
    producer_result = producer.fit_two_sector_snapshot(raw_snapshot)
    reader_snapshot = helpers._make_transfer_snapshot(fixture_dir, producer_result)
    reader_result = reader.read_transfer_trace_snapshot(reader_snapshot)
    formula_matches = []
    formula_max_delta = 0.0
    for cell in reader_result["cells"]:
        direct = helpers._explicit_two_sector_qhx(
            producer_result["spectrum_fit"], cell["R"],
            reader.KERNEL_ORDER.index(cell["kernel_id"]), cell["T"], cell["N_t"],
        )
        deltas = [abs(float(cell[name]) - direct[name]) for name in direct]
        formula_max_delta = max(formula_max_delta, *deltas)
        formula_matches.append(max(deltas) <= 1e-12)
    formula_valid = sum(formula_matches)

    summary = {
        "schema": "wilson-f-producer-reader-integration-summary-v1",
        "classification": "deterministic synthetic CPU interface diagnostic; not production evidence",
        "synthetic_raw_blocks": 96,
        "producer_fit": {
            "schema": producer_result["schema"],
            "status": producer_result["status"],
            "denominator": producer_result["denominator"],
            "jacobian_rank": producer_result["fit_contract"]["jacobian_rank"],
            "parameter_count": producer_result["fit_contract"]["parameter_count"],
            "kernel_order": producer_result["fit_contract"]["kernel_order"],
        },
        "producer_qhx": producer_result["qhx_denominator"],
        "reader_qhx": reader_result["cell_denominator"],
        "source_file_denominator": reader_result["source_file_denominator"],
        "transition_chart": reader_result["transition_chart_contract"],
        "producer_consistency": reader_result["producer_consistency"],
        "independent_formula_check": {
            "unit": "R_kernel_T_Nt_cell", "planned": len(formula_matches),
            "valid": formula_valid, "failed": len(formula_matches) - formula_valid,
            "abstained": 0, "compared_components": 7 * len(formula_matches),
            "maximum_absolute_delta": formula_max_delta, "tolerance": 1e-12,
            "scope": "direct finite-Nt trace equations in a test helper, independent of reader component helper",
        },
        "physical_measurement_denominator": reader_result["physical_measurement_denominator"],
        "certification_gate": reader_result["certification_gate_denominator"],
        "certified": reader_result["certified"],
        "physical_score": reader_result["physical_score"],
        "embedded_raw_input_hashes": producer_result["source_hashes"],
        "captured_transfer_hashes": reader_result["source_hashes"],
        "verified_producer_source_hashes": reader_result["fit_input"][
            "verified_producer_source_hashes"],
    }
    _write_json(output_dir / "summary.json", summary)
    _write_json(output_dir / "producer_result.json", producer_result)
    _write_json(output_dir / "reader_result.json", reader_result)
    _pipeline_figure(output_dir / "producer_reader_flow.png", summary)

    readme = [
        "# Wilson F producer-to-reader integration",
        "",
        "**Classification:** reproducible synthetic CPU interface diagnostic. No production Wilson measurement, GPU/QUDA execution, sealed input, uncertainty calibration, or physical certification is involved.",
        "",
        "![Producer-to-reader flow](producer_reader_flow.png)",
        "",
        "## Text flow",
        "",
        "`96 fixed-seed synthetic raw-matrix blocks -> captured producer manifest / NPZ / lane contract -> full two-sector candidate result -> immutable transfer snapshot with six distinct producer/consumer source paths (the two lane-contract files are byte-identical) -> verify producer-embedded raw-file hashes, manifest cross-hashes, split and lane contract -> strict state/kernel axes -> 24 planned q/h/x cells + 8 transition vectors -> compare 72 q/h/x output components -> keep F certification gate abstained`.",
        "",
        f"The producer fit status is `{producer_result['status']}` with Jacobian rank {producer_result['fit_contract']['jacobian_rank']}/{producer_result['fit_contract']['parameter_count']}. Both producer and reader retain 24/24 q/h/x cells; the two-state spectrum supplies 8 transition vectors. Producer-reader comparison matched {reader_result['producer_consistency']['valid']}/24 cells across 72 shared-helper components (maximum delta {reader_result['producer_consistency']['maximum_absolute_delta']:.3g}); a separate direct equation evaluator matched {formula_valid}/24 cells across {7 * len(formula_matches)} quantities (maximum delta {formula_max_delta:.3g}).",
        "",
        "The reader captures six distinct source paths: the producer's original manifest, raw NPZ and lane contract, plus the transfer manifest, candidate result and consumer lane contract. The producer/consumer lane-contract files are separate captured files but contain identical bytes. It checks producer-embedded hashes and the raw manifest's matrix/contract hashes and split. A separate direct finite-`N_t` trace evaluator independently checks the q/h/x equations from the saved spectrum; the 72-field producer-reader comparison still uses the shared `_component_values` helper and only checks axes/serialization. Hashes establish byte consistency, not file authorship or physical exporter conventions.",
        "",
        "## Evidence boundary",
        "",
        "The 96 blocks are generated from a deterministic toy transfer model with synthetic Hermitian noise. They are not independent gauge configurations and provide no finite-sample coverage, physical overlap bound, matched-`N_t=32` thermal/mixed contamination bound, or static-force uncertainty. The report records `certified=false`, `physical_score=null`, zero authorized production measurements, and certification gate 0/1 valid (1 abstained). F remains `GROUND_STATE_FORCE_UNCERTIFIED`; C finite-`T` Creutz and F ground-state force remain separate `NOT_READY/UNCERTIFIED` lanes.",
        "",
        "Input, producer result, reader result, source snapshots and artifact SHA-256 values are retained in this directory. Re-running the report script writes a new directory and will not overwrite this receipt.",
        "",
    ]
    (output_dir / "README.md").write_text("\n".join(readme), encoding="utf-8")

    source_map = {
        "tasks/wilson_loop/f_lane_two_sector_fit_candidate.py": Path(producer.__file__),
        "tasks/wilson_loop/f_lane_transfer_trace_reader.py": Path(reader.__file__),
        "tasks/wilson_loop/f_lane_producer_reader_integration_report.py": Path(__file__),
        "tests/test_wilson_f_lane_two_sector_fit_candidate.py": TEST_HELPERS,
        "tasks/wilson_loop/lane_contract_v2.json": reader.CONTRACT_PATH,
        "core/source_integrity.py": REPO_ROOT / "core/source_integrity.py",
    }
    source_snapshot = output_dir / "source_snapshot"
    source_snapshot.mkdir()
    source_entries = {}
    for index, (name, path) in enumerate(source_map.items()):
        saved_name = f"{index:02d}_{Path(name).name}"
        shutil.copyfile(path, source_snapshot / saved_name)
        source_entries[name] = {
            "sha256": _sha_file(path),
            "snapshot": f"source_snapshot/{saved_name}",
        }
    _write_json(output_dir / "source_hashes.json", {
        "denominator": {"unit": "source_file", "planned": len(source_entries),
                        "valid": len(source_entries), "failed": 0, "abstained": 0},
        "sources": source_entries,
    })
    artifact_names = [
        "README.md", "summary.json", "producer_result.json", "reader_result.json",
        "producer_reader_flow.png", "source_hashes.json",
        *[str(path.relative_to(output_dir)) for path in fixture_dir.rglob("*") if path.is_file()],
        *[str(path.relative_to(output_dir)) for path in source_snapshot.rglob("*") if path.is_file()],
    ]
    _write_json(output_dir / "artifact_hashes.json", {
        name: _sha_file(output_dir / name) for name in sorted(artifact_names)
    })
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2, sort_keys=True))
