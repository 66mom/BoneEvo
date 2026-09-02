#!/usr/bin/env python3
"""Evaluate locked CP07-R predictions through point estimate and patient bootstrap."""

from __future__ import annotations

import json
from pathlib import Path

import yaml

from boneevo_openonly.cp06 import canonical_json_bytes, deterministic_gzip, sha256_file, tsv_bytes, write_bytes
from boneevo_openonly.cp07.evaluate import (
    bootstrap_patient_delta_mae,
    patient_delta_mae,
    patient_weighted_delta_mae,
    patient_weighted_mae_pair,
    percentile_interval,
    read_predictions,
)


ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config/cp07r_corrective.yaml"
PRIMARY_MANIFEST = ROOT / "data/manifests/cp07r_corrected_primary_prediction_manifest.json"


def main() -> int:
    config = yaml.safe_load(CONFIG.read_text("utf-8"))
    primary = json.loads(PRIMARY_MANIFEST.read_text("utf-8"))
    if primary.get("status") != "CP07R_CORRECTED_PREDICTIONS_COMPLETE_METRIC_NOT_EVALUATED":
        raise ValueError("cp07r_primary_manifest_invalid")
    prediction_path = ROOT / primary["outputs"]["predictions"]
    if sha256_file(prediction_path) != primary["outputs"]["predictions_sha256"]:
        raise ValueError("cp07r_prediction_drift")
    rows = read_predictions(prediction_path)
    baseline, extended = patient_weighted_mae_pair(rows)
    delta = patient_weighted_delta_mae(rows)
    patient_deltas = patient_delta_mae(rows)
    repetitions = int(config["evaluation"]["bootstrap_repetitions"])
    bootstrap = bootstrap_patient_delta_mae(
        rows,
        repetitions=repetitions,
        seed=int(config["analysis_seed"]) + int(config["evaluation"]["bootstrap_seed_namespace"]),
    )
    lower, upper = percentile_interval(bootstrap)
    summary_path = ROOT / "results/tables/cp07r_corrected_patient_summary.tsv"
    by_patient: dict[str, list[object]] = {}
    for row in rows:
        by_patient.setdefault(row.patient_id, []).append(row)
    patient_rows = []
    for patient in sorted(by_patient):
        values = by_patient[patient]
        base = sum(abs(item.target - item.prediction_baseline) for item in values) / len(values)
        ext = sum(abs(item.target - item.prediction_extended) for item in values) / len(values)
        patient_rows.append(
            {
                "patient_id": patient,
                "paired_patient_gene_rows": len(values),
                "baseline_mae": base,
                "extended_mae": ext,
                "delta_mae": base - ext,
                "direction": "POSITIVE" if base - ext > 0 else "NEGATIVE_OR_ZERO",
            }
        )
    write_bytes(summary_path, tsv_bytes(patient_rows, tuple(patient_rows[0])))
    bootstrap_path = ROOT / "results/tables/cp07r_corrected_patient_bootstrap.tsv.gz"
    write_bytes(
        bootstrap_path,
        deterministic_gzip(
            tsv_bytes(
                ({"replicate": index, "delta_mae": value} for index, value in enumerate(bootstrap, 1)),
                ("replicate", "delta_mae"),
            )
        ),
    )
    point_path = ROOT / "results/tables/cp07r_corrected_point_estimate.tsv"
    point_rows = [
        {
            "analysis": "CP07R_PRIMARY_WITH_VARIANT_COUNT_AND_CNA",
            "analysis_status": "POST_HOC_INTEGRITY_CORRECTION_NOT_CONFIRMATORY",
            "patients": len(patient_deltas),
            "paired_patient_gene_rows": len(rows),
            "baseline_mae": baseline,
            "extended_mae": extended,
            "delta_mae": delta,
            "relative_improvement": delta / baseline if baseline else 0.0,
            "bootstrap_repetitions": repetitions,
            "bootstrap_ci_lower": lower,
            "bootstrap_ci_upper": upper,
            "patients_positive": sum(value > 0 for value in patient_deltas.values()),
            "patients_negative_or_zero": sum(value <= 0 for value in patient_deltas.values()),
            "historical_gate_c": "FAIL_GATE_C_IMMUTABLE",
        }
    ]
    write_bytes(point_path, tsv_bytes(point_rows, tuple(point_rows[0])))
    manifest = {
        "schema_version": "boneevo.cp07r.point-bootstrap-manifest.v1",
        "status": "CP07R_POINT_BOOTSTRAP_COMPLETE",
        "analysis_status": "POST_HOC_INTEGRITY_CORRECTION_NOT_CONFIRMATORY",
        "historical_gate_c": "FAIL_GATE_C_IMMUTABLE",
        "primary": point_rows[0],
        "outputs": {},
    }
    for label, path in {
        "point_estimate": point_path,
        "patient_summary": summary_path,
        "patient_bootstrap": bootstrap_path,
    }.items():
        manifest["outputs"][label] = path.relative_to(ROOT).as_posix()
        manifest["outputs"][f"{label}_sha256"] = sha256_file(path)
    manifest_path = ROOT / "data/manifests/cp07r_corrective_point_manifest.json"
    write_bytes(manifest_path, canonical_json_bytes(manifest))
    print(json.dumps({"status": manifest["status"], "primary": manifest["primary"]}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
