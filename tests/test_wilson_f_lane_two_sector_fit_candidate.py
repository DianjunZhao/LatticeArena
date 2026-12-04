from __future__ import annotations

from dataclasses import replace
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

import numpy as np
import pytest

from core.npz_safety import validate_npz_payload
from core.source_integrity import capture_source_snapshot
from tasks.wilson_loop import f_lane_two_sector_fit_candidate as candidate
from tasks.wilson_loop import f_lane_finite_nt_trace_diagnostic as toy
from tasks.wilson_loop import f_lane_transfer_trace_reader as trace_reader
from tasks.wilson_loop.f_lane_two_sector_fit_candidate import (
    RAW_MANIFEST_SCHEMA,
    RAW_SCHEMA,
    NT_VALUES,
    R_VALUES,
    T_VALUES,
    _validate_raw_snapshot,
    fit_two_sector_snapshot,
)


def _digest(value: bytes) -> str:
    return sha256(value).hexdigest()


def _json_bytes(value) -> bytes:
    return (json.dumps(value, sort_keys=True, separators=(",", ":")) + "\n").encode()


def _make_snapshot(tmp_path: Path, *, split_id="F-synthetic-development",
                   dimension_order="block,Nt,R,T,i,j", nonhermitian=False,
                   block_ids=None):
    nblocks = 96
    rng = np.random.default_rng(2026112712)
    matrices = np.empty((nblocks, 2, 2, 5, 3, 3), dtype=np.complex128)
    for radius_index, radius in enumerate(R_VALUES):
        static = toy.STATIC_ENERGIES[radius][:2]
        amplitudes = toy.TRANSITION_OVERLAPS[radius_index, :, :2, :]
        for nt_index, temporal_extent in enumerate(NT_VALUES):
            partition = float(np.sum(np.exp(-toy.VACUUM_ENERGIES * temporal_extent)))
            for time_index, time_extent in enumerate(T_VALUES):
                weights = np.exp(
                    -toy.VACUUM_ENERGIES[:, None] * (temporal_extent - time_extent)
                    -static[None, :] * time_extent
                ) / partition
                mean = np.einsum("mn,mni,mnj->ij", weights, amplitudes,
                                 amplitudes.conj(), optimize=True)
                sigma = max(float(np.max(np.abs(mean))) * 0.003, 1e-9)
                for block in range(nblocks):
                    raw = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
                    noise = 0.5 * (raw + raw.conj().T)
                    noise[np.diag_indices(3)] = rng.normal(size=3)
                    matrices[block, nt_index, radius_index, time_index] = mean + sigma * noise
    if nonhermitian:
        matrices[0, 0, 0, 0, 0, 1] += 1e-3j

    data_stream = BytesIO()
    ids = np.arange(nblocks) if block_ids is None else np.asarray(block_ids)
    np.savez_compressed(
        data_stream, schema=np.asarray(RAW_SCHEMA), block_ids=ids,
        correlator_matrices=matrices, R_values=np.asarray(R_VALUES),
        temporal_extents=np.asarray(NT_VALUES), time_slices=np.asarray(T_VALUES),
    )
    data = data_stream.getvalue()
    contract = (Path(__file__).resolve().parents[1]
                / "tasks/wilson_loop/lane_contract_v2.json").read_bytes()
    manifest = {
        "schema": RAW_MANIFEST_SCHEMA, "split_id": split_id,
        "geometry": "S16T16", "action": "wilson_gauge_beta6",
        "boundary_conditions": "periodic", "radius_order": list(R_VALUES),
        "temporal_extents": list(NT_VALUES), "time_slices": list(T_VALUES),
        "dimension_order": dimension_order,
        "matrix_sha256": _digest(data), "lane_contract_sha256": _digest(contract),
    }
    manifest_bytes = _json_bytes(manifest)
    (tmp_path / "manifest.json").write_bytes(manifest_bytes)
    (tmp_path / "raw.npz").write_bytes(data)
    (tmp_path / "lane_contract.json").write_bytes(contract)
    expected = {
        "manifest": _digest(manifest_bytes), "raw_matrices": _digest(data),
        "lane_contract": _digest(contract),
    }
    snapshot = capture_source_snapshot(
        tmp_path, expected,
        {"manifest": "manifest.json", "raw_matrices": "raw.npz",
         "lane_contract": "lane_contract.json"},
    )
    return snapshot, matrices


def _make_transfer_snapshot(tmp_path: Path, result: dict[str, object]):
    contract_bytes = trace_reader.CONTRACT_PATH.read_bytes()
    (tmp_path / "producer_lane_contract.json").write_bytes(
        (tmp_path / "lane_contract.json").read_bytes()
    )
    fit_bytes = _json_bytes(result)
    manifest = {
        "schema": trace_reader.MANIFEST_SCHEMA,
        "split_id": result["split_id"],
        "chain_id": "synthetic-fixed-seed-chain-not-production",
        "geometry": "S16T16",
        "action": "wilson_gauge_beta6",
        "radius_order": list(trace_reader.RADIUS_ORDER),
        "kernel_order": list(trace_reader.KERNEL_ORDER),
        "time_extents": list(trace_reader.TIME_EXTENTS),
        "temporal_extents": list(trace_reader.TEMPORAL_EXTENTS),
        "fit_summary_sha256": _digest(fit_bytes),
        "source_protocol_sha256": _digest(contract_bytes),
    }
    manifest_bytes = _json_bytes(manifest)
    (tmp_path / "transfer_manifest.json").write_bytes(manifest_bytes)
    (tmp_path / "fit_result.json").write_bytes(fit_bytes)
    names = {
        "transfer_manifest": "transfer_manifest.json",
        "transfer_fit": "fit_result.json",
        "lane_contract": "lane_contract.json",
        "producer_manifest": "manifest.json",
        "producer_raw_matrices": "raw.npz",
        "producer_lane_contract": "producer_lane_contract.json",
    }
    expected = {
        alias: _digest((tmp_path / filename).read_bytes())
        for alias, filename in names.items()
    }
    return capture_source_snapshot(tmp_path, expected, names)


def _explicit_two_sector_qhx(spectrum: dict[str, object], radius: int,
                             operator_index: int, time_extent: int,
                             temporal_extent: int) -> dict[str, float]:
    """Directly evaluate the finite-Nt trace equations without reader helpers."""
    vacuum = np.asarray(spectrum["vacuum_energies"], dtype=float)
    static = np.asarray(spectrum["static_energies_by_R"][str(radius)], dtype=float)
    pairs = np.asarray(spectrum["transition_overlaps_by_R"][str(radius)], dtype=float)
    amplitudes = pairs[..., 0] + 1j * pairs[..., 1]
    ground_overlap = abs(amplitudes[0, 0, operator_index]) ** 2
    e0 = static[0]
    q = sum(
        abs(amplitudes[0, n, operator_index]) ** 2 / ground_overlap
        * np.exp(-(static[n] - e0) * time_extent)
        for n in range(1, len(static))
    )
    h = sum(
        abs(amplitudes[m, 0, operator_index]) ** 2 / ground_overlap
        * np.exp(-vacuum[m] * (temporal_extent - time_extent))
        for m in range(1, len(vacuum))
    )
    x = sum(
        abs(amplitudes[m, n, operator_index]) ** 2 / ground_overlap
        * np.exp(-vacuum[m] * (temporal_extent - time_extent)
                 -(static[n] - e0) * time_extent)
        for m in range(1, len(vacuum))
        for n in range(1, len(static))
    )
    partition = np.sum(np.exp(-vacuum * temporal_extent))
    full_trace = sum(
        abs(amplitudes[m, n, operator_index]) ** 2
        * np.exp(-vacuum[m] * (temporal_extent - time_extent)
                 -static[n] * time_extent)
        for m in range(len(vacuum)) for n in range(len(static))
    ) / partition
    ground_trace = (
        ground_overlap * np.exp(-vacuum[0] * (temporal_extent - time_extent)
                                -static[0] * time_extent) / partition
    )
    ratio = full_trace / ground_trace
    reconstructed = 1.0 + q + h + x
    return {
        "q": float(q), "h": float(h), "x": float(x),
        "delta_log": float(np.log1p(q + h + x)),
        "full_to_ground_ratio": float(ratio),
        "reconstructed_ratio": float(reconstructed),
        "decomposition_abs_error": float(abs(ratio - reconstructed)),
    }


def test_two_sector_fit_recovers_full_rank_synthetic_candidate(tmp_path):
    snapshot, _ = _make_snapshot(tmp_path)
    (tmp_path / "raw.npz").write_bytes(b"replaced after capture")
    result = fit_two_sector_snapshot(snapshot)
    assert result["schema"] == "wilson-f-two-sector-fit-candidate-v1"
    assert result["status"] == "two_sector_fit_candidate"
    assert result["certified"] is False and result["physical_score"] is None
    assert result["denominator"] == {
        "planned": 1, "valid": 1, "failed": 0, "abstained": 0,
    }
    assert result["fit_contract"]["parameter_count"] == 45
    assert result["fit_contract"]["data_components"] == 180
    assert result["fit_contract"]["jacobian_rank"] == 45
    assert result["fit_contract"]["kernel_order"] == list(trace_reader.KERNEL_ORDER)
    assert abs(result["spectrum_fit"]["vacuum_energies"][1]
               - toy.VACUUM_ENERGIES[1]) < 0.1
    for radius in R_VALUES:
        fitted = np.asarray(result["spectrum_fit"]["static_energies_by_R"][str(radius)])
        assert np.allclose(fitted, toy.STATIC_ENERGIES[radius][:2], atol=0.12, rtol=0)
    force = result["force_estimand_diagnostic"]
    fitted_force = (
        result["spectrum_fit"]["static_energies_by_R"]["3"][0]
        - result["spectrum_fit"]["static_energies_by_R"]["2"][0]
    )
    assert force["primary_estimand"] == "absolute_stout_ground_state_discrete_static_force"
    assert force["absolute_stout_force_from_shared_spectrum"] == pytest.approx(fitted_force)
    assert force["identity_comparison_force_from_shared_spectrum"] == pytest.approx(fitted_force)
    assert force["stout_minus_identity_ground_state_difference"] == 0.0
    assert force["uncertainty_calibrated"] is False
    assert force["physical_score"] is None
    assert result["qhx_denominator"] == {
        "planned": 24, "valid": 24, "failed": 0, "abstained": 0,
    }
    assert len(result["qhx_rows"]) == 24
    assert max(row["decomposition_abs_error"] for row in result["qhx_rows"]) < 1e-10
    assert any("independently reviewed" in gate for gate in result["open_gates"])


def test_full_producer_result_flows_through_transfer_trace_reader(tmp_path):
    producer_snapshot, _ = _make_snapshot(tmp_path)
    producer = fit_two_sector_snapshot(producer_snapshot)
    assert producer["status"] == "two_sector_fit_candidate"

    transfer_snapshot = _make_transfer_snapshot(tmp_path, producer)
    assert (tmp_path / "producer_lane_contract.json").resolve() != (
        tmp_path / "lane_contract.json"
    ).resolve()
    assert (tmp_path / "producer_lane_contract.json").read_bytes() == (
        tmp_path / "lane_contract.json"
    ).read_bytes()
    result = trace_reader.read_transfer_trace_snapshot(transfer_snapshot)

    assert result["schema"] == trace_reader.RESULT_SCHEMA
    assert result["fit_input"]["format"] == "full_two_sector_candidate_result"
    assert result["fit_input"]["producer_status"] == "two_sector_fit_candidate"
    assert result["fit_input"]["producer_source_bytes_verified"] is True
    assert result["source_file_denominator"] == {
        "unit": "captured_source_file", "planned": 6,
        "valid": 6, "failed": 0, "abstained": 0,
    }
    assert result["cell_denominator"] == {
        "unit": "R_kernel_T_Nt_cell", "planned": 24,
        "valid": 24, "failed": 0, "abstained": 0,
    }
    assert result["transition_chart_contract"]["planned"] == 8
    assert len(result["transition_chart_status"]) == 8
    assert result["producer_consistency"] == {
        "unit": "R_operator_T_N_t_cell", "planned": 24,
        "valid": 24, "failed": 0, "abstained": 0,
        "status": "MATCHED", "compared_components": 72,
        "maximum_absolute_delta": 0.0, "tolerance": 1e-12,
        "scope": "schema/axis/serialization consistency; producer and reader share the component formula helper",
    }
    assert result["certified"] is False and result["physical_score"] is None
    assert result["physical_measurement_denominator"]["planned"] == 0
    assert result["certification_gate_denominator"] == {
        "unit": "F_lane_certification_gate", "planned": 1,
        "valid": 0, "failed": 0, "abstained": 1,
    }

    direct_max_delta = 0.0
    for cell in result["cells"]:
        direct = _explicit_two_sector_qhx(
            producer["spectrum_fit"], cell["R"],
            trace_reader.KERNEL_ORDER.index(cell["kernel_id"]),
            cell["T"], cell["N_t"],
        )
        for field, expected in direct.items():
            delta = abs(cell[field] - expected)
            direct_max_delta = max(direct_max_delta, delta)
            assert delta <= 1e-12
    assert direct_max_delta <= 1e-12

    for alias, source_key in (
        ("producer_manifest", "manifest"),
        ("producer_raw_matrices", "raw_matrices"),
        ("producer_lane_contract", "lane_contract"),
    ):
        corrupted = replace(
            transfer_snapshot,
            source_bytes={**transfer_snapshot.source_bytes,
                          alias: f"changed {alias} bytes".encode()},
        )
        with pytest.raises(ValueError, match=f"captured producer {source_key} bytes"):
            trace_reader.read_transfer_trace_snapshot(corrupted)


@pytest.mark.parametrize(("field", "forged_value"), [
    ("matrix_sha256", "0" * 64),
    ("lane_contract_sha256", "f" * 64),
    ("split_id", "F-forged-development"),
])
def test_full_candidate_reader_rejects_rehashed_producer_manifest_mismatch(
    tmp_path, field, forged_value,
):
    producer_snapshot, _ = _make_snapshot(tmp_path)
    producer = fit_two_sector_snapshot(producer_snapshot)
    manifest = json.loads((tmp_path / "manifest.json").read_text(encoding="utf-8"))
    manifest[field] = forged_value
    manifest_bytes = _json_bytes(manifest)
    (tmp_path / "manifest.json").write_bytes(manifest_bytes)
    # Rebind the candidate to the changed manifest hash. This bypasses the
    # outer hash mismatch so the semantic cross-link itself must reject it.
    producer["source_hashes"]["manifest"] = _digest(manifest_bytes)

    transfer_snapshot = _make_transfer_snapshot(tmp_path, producer)
    with pytest.raises(
        ValueError,
        match="captured producer manifest does not close raw bytes, split or lane contract",
    ):
        trace_reader.read_transfer_trace_snapshot(transfer_snapshot)


def test_failed_producer_fit_keeps_all_transfer_cells_abstained(tmp_path):
    producer_snapshot, _ = _make_snapshot(tmp_path)
    result = fit_two_sector_snapshot(producer_snapshot)
    result.update({
        "status": "two_sector_fit_failed",
        "denominator": {"planned": 1, "valid": 0, "failed": 1, "abstained": 0},
        "qhx_denominator": {"planned": 24, "valid": 0, "failed": 0, "abstained": 24},
        "qhx_rows": [],
        "fit": None,
        "spectrum_fit": None,
    })

    transfer_snapshot = _make_transfer_snapshot(tmp_path, result)
    diagnostic = trace_reader.read_transfer_trace_snapshot(transfer_snapshot)

    assert diagnostic["status"] == "ABSTAIN_PRODUCER_FIT_NOT_FULL_RANK"
    assert diagnostic["cell_denominator"] == {
        "unit": "R_kernel_T_Nt_cell", "planned": 24,
        "valid": 0, "failed": 0, "abstained": 24,
    }
    assert all(row["status"] == "NOT_EVALUABLE" for row in diagnostic["cells"])
    assert diagnostic["transition_chart_contract"]["planned"] == 8
    assert diagnostic["transition_chart_contract"]["fixed_status_counts"] == {
        "IN_BOUNDS": 0, "OUT_OF_BOUNDS": 0, "NOT_EVALUABLE": 8,
    }
    assert diagnostic["producer_consistency"]["abstained"] == 24
    assert diagnostic["fit_input"]["producer_source_bytes_verified"] is True
    assert diagnostic["certified"] is False and diagnostic["physical_score"] is None


def test_two_sector_gls_reports_regularization_and_diagnostic_qhx_intervals(tmp_path):
    snapshot, _ = _make_snapshot(tmp_path)
    result = fit_two_sector_snapshot(
        snapshot, objective_mode="regularized_full_covariance",
        return_uncertainty_state=True,
    )

    assert result["status"] == "two_sector_fit_candidate"
    assert result["certified"] is False and result["physical_score"] is None
    contract = result["fit_contract"]
    assert contract["objective_mode"] == "regularized_full_covariance"
    covariance = contract["covariance_diagnostics"]
    assert covariance["block_count"] == 96
    assert covariance["component_count"] == 180
    assert covariance["diagonal_shrinkage"] == 0.25
    assert covariance["regularized_min_eigenvalue"] > 0.0
    assert covariance["condition_number"] > 1.0
    assert contract["qhx_interval_coverage_calibrated"] is False
    assert "Bonferroni across 72" in contract["qhx_interval_method"]
    uncertainty = result["parameter_uncertainty_state"]
    assert uncertainty["schema"] == "wilson-two-sector-asymptotic-fit-covariance-v1"
    assert np.asarray(uncertainty["parameter_estimate"]).shape == (45,)
    covariance = np.asarray(uncertainty["parameter_covariance"])
    assert covariance.shape == (45, 45)
    assert np.allclose(covariance, covariance.T, atol=1e-10)
    assert np.linalg.eigvalsh(covariance)[0] >= -1e-10
    assert "not a calibrated" in uncertainty["interpretation"]

    force = result["force_estimand_diagnostic"]
    interval = force["absolute_stout_force_delta_interval"]
    assert interval["estimate"] == pytest.approx(force["absolute_stout_force_from_shared_spectrum"])
    assert interval["standard_error"] > 0.0
    assert interval["lower_95"] < interval["estimate"] < interval["upper_95"]
    assert interval["finite_sample_coverage_calibrated"] is False
    assert interval["force_unit"] == "a_t_energy difference per one spatial lattice step (Delta R=1)"

    assert result["qhx_denominator"] == {
        "planned": 24, "valid": 24, "failed": 0, "abstained": 0,
    }
    for row in result["qhx_rows"]:
        for name in ("q", "h", "x"):
            interval = row["delta_intervals"][name]
            assert interval["delta_standard_error"] >= 0.0
            assert interval["upper_97_5_pointwise"] >= interval["estimate"]
            assert interval["upper_95_bonferroni_72"] >= interval["upper_97_5_pointwise"]


def test_absolute_force_delta_gradient_matches_finite_difference():
    parameters = np.zeros(45, dtype=float)
    parameters[1] = -0.7
    parameters[23] = 0.4
    gradient = candidate._absolute_force_gradient(parameters)
    step = 1e-6
    for index in (1, 23):
        plus = parameters.copy()
        minus = parameters.copy()
        plus[index] += step
        minus[index] -= step
        plus_static = candidate._decode(plus)[1]
        minus_static = candidate._decode(minus)[1]
        plus_force = plus_static[1, 0] - plus_static[0, 0]
        minus_force = minus_static[1, 0] - minus_static[0, 0]
        numerical = (plus_force - minus_force) / (2 * step)
        assert gradient[index] == pytest.approx(numerical, rel=1e-8, abs=1e-9)
    assert np.count_nonzero(gradient) == 2

    parameters[1], parameters[23] = -1e308, 1e308
    stable = candidate._absolute_force_gradient(parameters)
    assert np.isfinite(stable).all()
    assert stable[1] == 0.0 and stable[23] == 1.0


def test_two_sector_fit_rejects_unknown_objective_mode(tmp_path):
    snapshot, _ = _make_snapshot(tmp_path)
    with pytest.raises(ValueError, match="objective_mode"):
        fit_two_sector_snapshot(snapshot, objective_mode="unregularized")


def test_two_sector_reader_rejects_closed_or_wrong_axis_manifest(tmp_path):
    snapshot, _ = _make_snapshot(tmp_path, split_id="F-holdout-closed")
    with pytest.raises(ValueError, match="open F"):
        _validate_raw_snapshot(snapshot, manifest_name="manifest",
                               matrix_name="raw_matrices", contract_name="lane_contract")
    other = tmp_path / "axis"
    other.mkdir()
    snapshot, _ = _make_snapshot(other, dimension_order="block,R,Nt,T,i,j")
    with pytest.raises(ValueError, match="axis order"):
        _validate_raw_snapshot(snapshot, manifest_name="manifest",
                               matrix_name="raw_matrices", contract_name="lane_contract")


def test_two_sector_reader_rejects_nonhermitian_matrix_and_stale_snapshot(tmp_path):
    snapshot, _ = _make_snapshot(tmp_path, nonhermitian=True)
    with pytest.raises(ValueError, match="non-Hermitian"):
        _validate_raw_snapshot(snapshot, manifest_name="manifest",
                               matrix_name="raw_matrices", contract_name="lane_contract")
    good = tmp_path / "good"
    good.mkdir()
    snapshot, _ = _make_snapshot(good)
    corrupted = snapshot.source_bytes["raw_matrices"] + b" "
    forged = replace(snapshot, source_bytes={**snapshot.source_bytes, "raw_matrices": corrupted})
    with pytest.raises(ValueError, match="captured hash"):
        _validate_raw_snapshot(forged, manifest_name="manifest",
                               matrix_name="raw_matrices", contract_name="lane_contract")


def test_two_sector_reader_rejects_unsigned_block_id_wraparound_order(tmp_path):
    ids = np.arange(96, dtype=np.uint64)
    ids[-1] = 0
    snapshot, _ = _make_snapshot(tmp_path, block_ids=ids)
    with pytest.raises(ValueError, match="strictly increasing"):
        _validate_raw_snapshot(snapshot, manifest_name="manifest",
                               matrix_name="raw_matrices", contract_name="lane_contract")


def test_two_sector_reader_checks_npz_expansion_before_numpy_load(tmp_path, monkeypatch):
    snapshot, _ = _make_snapshot(tmp_path)

    def restrictive_preflight(payload):
        return validate_npz_payload(payload, max_uncompressed_bytes=1024)

    def numpy_load_must_not_run(*args, **kwargs):
        raise AssertionError("numpy.load ran before NPZ expansion preflight")

    monkeypatch.setattr(candidate, "validate_npz_payload", restrictive_preflight)
    monkeypatch.setattr(candidate.np, "load", numpy_load_must_not_run)
    with pytest.raises(ValueError, match="uncompressed size limit"):
        _validate_raw_snapshot(snapshot, manifest_name="manifest",
                               matrix_name="raw_matrices", contract_name="lane_contract")


def test_producer_reader_integration_report_hashes_and_counts():
    repo_root = Path(__file__).resolve().parents[1]
    report_dir = repo_root / "tasks/wilson_loop/f_lane_producer_reader_integration_20261129_v5"
    sources = json.loads((report_dir / "source_hashes.json").read_text())
    artifacts = json.loads((report_dir / "artifact_hashes.json").read_text())
    summary = json.loads((report_dir / "summary.json").read_text())

    assert sources["denominator"] == {
        "unit": "source_file", "planned": 6, "valid": 6,
        "failed": 0, "abstained": 0,
    }
    for source, entry in sources["sources"].items():
        snapshot_bytes = (report_dir / entry["snapshot"]).read_bytes()
        assert sha256(snapshot_bytes).hexdigest() == entry["sha256"]
    for name, expected in artifacts.items():
        assert sha256((report_dir / name).read_bytes()).hexdigest() == expected

    assert summary["synthetic_raw_blocks"] == 96
    assert summary["producer_fit"]["denominator"] == {
        "planned": 1, "valid": 1, "failed": 0, "abstained": 0,
    }
    assert summary["producer_qhx"] == {
        "planned": 24, "valid": 24, "failed": 0, "abstained": 0,
    }
    assert summary["reader_qhx"]["planned"] == 24
    assert summary["source_file_denominator"] == {
        "unit": "captured_source_file", "planned": 6,
        "valid": 6, "failed": 0, "abstained": 0,
    }
    assert set(summary["verified_producer_source_hashes"]) == {
        "producer_manifest", "producer_raw_matrices", "producer_lane_contract",
    }
    assert summary["transition_chart"]["planned"] == 8
    assert summary["producer_consistency"]["valid"] == 24
    assert summary["independent_formula_check"] == {
        "unit": "R_kernel_T_Nt_cell", "planned": 24,
        "valid": 24, "failed": 0, "abstained": 0,
        "compared_components": 168, "maximum_absolute_delta": pytest.approx(0.0),
        "tolerance": 1e-12,
        "scope": "direct finite-Nt trace equations in a test helper, independent of reader component helper",
    }
    assert summary["physical_measurement_denominator"]["planned"] == 0
    assert summary["certification_gate"] == {
        "unit": "F_lane_certification_gate", "planned": 1,
        "valid": 0, "failed": 0, "abstained": 1,
    }
    assert summary["certified"] is False and summary["physical_score"] is None
