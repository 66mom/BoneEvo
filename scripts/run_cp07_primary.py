#!/usr/bin/env python3
"""Run frozen, leakage-safe CP07 paired outer predictions."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
from typing import Mapping, Sequence

import yaml

from boneevo_openonly.cp06 import (
    canonical_json_bytes,
    deterministic_gzip,
    sha256_file,
    tsv_bytes,
    write_bytes,
)
from boneevo_openonly.cp07.features import read_occurrences
from boneevo_openonly.cp07.io import MolecularDataError, load_molecular_data
from boneevo_openonly.cp07.pipeline import CP07PipelineError, FoldAudit, OuterPrediction, run_outer_fold


class CP07PrimaryError(RuntimeError):
    """Fail-closed CP07 primary prediction violation."""


PREDICTION_HEADER = (
    "patient_id",
    "gene_entrez_id",
    "target",
    "prediction_baseline",
    "prediction_extended",
    "abs_error_baseline",
    "abs_error_extended",
    "baseline_penalty",
    "extended_penalty",
)

AUDIT_HEADER = (
    "held_out_patient",
    "training_patient_count",
    "patient_overlap_count",
    "inner_fold_count",
    "train_record_count",
    "eval_record_count",
    "baseline_penalty",
    "extended_penalty",
    "baseline_inner_mae",
    "extended_inner_mae",
    "train_feature_unavailable_count",
    "eval_feature_unavailable_count",
    "train_target_unavailable_count",
    "eval_target_unavailable_count",
)


def _mapping(value: object, code: str) -> Mapping[str, object]:
    if not isinstance(value, dict):
        raise CP07PrimaryError(code)
    return value


def _relative(root: Path, value: object) -> Path:
    if not isinstance(value, str) or not value:
        raise CP07PrimaryError("CP07_PATH_INVALID")
    path = (root / value).resolve()
    try:
        path.relative_to(root)
    except ValueError as exc:
        raise CP07PrimaryError("CP07_PATH_OUTSIDE_ROOT") from exc
    return path


def _prediction_rows(predictions: Sequence[OuterPrediction]) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for record in sorted(predictions, key=lambda row: (row.patient_id, row.gene_entrez_id)):
        values = (
            record.target,
            record.prediction_baseline,
            record.prediction_extended,
            record.baseline_penalty,
            record.extended_penalty,
        )
        if not all(math.isfinite(value) for value in values):
            raise CP07PrimaryError("NONFINITE_OUTER_PREDICTION")
        rows.append(
            {
                "patient_id": record.patient_id,
                "gene_entrez_id": record.gene_entrez_id,
                "target": record.target,
                "prediction_baseline": record.prediction_baseline,
                "prediction_extended": record.prediction_extended,
                "abs_error_baseline": abs(record.target - record.prediction_baseline),
                "abs_error_extended": abs(record.target - record.prediction_extended),
                "baseline_penalty": record.baseline_penalty,
                "extended_penalty": record.extended_penalty,
            }
        )
    return rows


def _audit_rows(audits: Sequence[FoldAudit]) -> list[dict[str, object]]:
    return [
        {field: getattr(record, field) for field in AUDIT_HEADER}
        for record in sorted(audits, key=lambda row: row.held_out_patient)
    ]


def run_primary(root: Path, config_path: Path) -> dict[str, object]:
    root = root.resolve()
    config = yaml.safe_load(config_path.resolve().read_text("utf-8"))
    config_map = _mapping(config, "CP07_CONFIG_INVALID")
    if config_map.get("schema_version") != "boneevo.cp07.incremental-value-config.v1":
        raise CP07PrimaryError("CP07_CONFIG_INVALID")

    start_gate_path = root / "reports/checkpoints/CP07_start/start_gate.json"
    target_gate_path = root / "reports/checkpoints/CP07_start/target_gate.json"
    start_gate = _mapping(json.loads(start_gate_path.read_text("utf-8")), "CP07_START_GATE_INVALID")
    target_gate = _mapping(json.loads(target_gate_path.read_text("utf-8")), "CP07_TARGET_GATE_INVALID")
    if (
        start_gate.get("status") != "PASS_CP07_START_GATE"
        or start_gate.get("association_or_model_result_viewed") is not False
    ):
        raise CP07PrimaryError("CP07_START_GATE_INVALID")
    if (
        target_gate.get("status") != "PASS_CP07_TARGET_GATE"
        or target_gate.get("association_or_model_result_viewed") is not False
        or target_gate.get("target_values_exported") is not False
    ):
        raise CP07PrimaryError("CP07_TARGET_GATE_INVALID")

    sources = _mapping(config_map.get("source_files"), "CP07_SOURCE_FILES_MISSING")
    outputs = _mapping(start_gate.get("outputs"), "CP07_START_OUTPUTS_INVALID")
    backbone_path = _relative(root, outputs.get("variant_occurrences"))
    if sha256_file(backbone_path) != outputs.get("variant_occurrences_sha256"):
        raise CP07PrimaryError("CP07_BACKBONE_DRIFT")
    occurrences = read_occurrences(backbone_path)
    if not occurrences:
        raise CP07PrimaryError("CP07_OCCURRENCES_EMPTY")

    molecular = load_molecular_data(
        _relative(root, sources.get("rna_tpm")),
        _relative(root, sources.get("gene_level_cna")),
        _relative(root, sources.get("clinical_sample")),
    )
    occurrence_patients = {row.patient_id for row in occurrences}
    analysis_patients = tuple(
        sorted(occurrence_patients & molecular.rna_patients & molecular.cna_patients)
    )
    target_counts = _mapping(target_gate.get("counts"), "CP07_TARGET_COUNTS_INVALID")
    expected_patients = int(target_counts.get("analysis_patients", -1))
    if len(analysis_patients) != expected_patients:
        raise CP07PrimaryError("ANALYSIS_PATIENT_COUNT_DRIFT")

    model = _mapping(config_map.get("model"), "CP07_MODEL_CONFIG_INVALID")
    target = _mapping(config_map.get("target"), "CP07_TARGET_CONFIG_INVALID")
    penalties_raw = model.get("penalties")
    if not isinstance(penalties_raw, list) or not penalties_raw:
        raise CP07PrimaryError("CP07_PENALTIES_INVALID")
    penalties = tuple(float(value) for value in penalties_raw)
    if any(not math.isfinite(value) or value <= 0 for value in penalties):
        raise CP07PrimaryError("CP07_PENALTIES_INVALID")
    seed = int(config_map.get("analysis_seed", -1))
    inner_folds = int(model.get("inner_folds", -1))
    min_training_n = int(target.get("min_complete_training_patients", -1))

    predictions: list[OuterPrediction] = []
    audits: list[FoldAudit] = []
    total = len(analysis_patients)
    for index, held_out in enumerate(analysis_patients, start=1):
        print(f"CP07 outer fold {index}/{total}: {held_out}", flush=True)
        fold_predictions, audit = run_outer_fold(
            occurrences,
            molecular,
            analysis_patients,
            held_out_patient=held_out,
            penalties=penalties,
            seed=seed,
            inner_folds=inner_folds,
            min_training_n=min_training_n,
        )
        if audit.patient_overlap_count != 0:
            raise CP07PrimaryError("OUTER_PATIENT_OVERLAP")
        predictions.extend(fold_predictions)
        audits.append(audit)

    prediction_rows = _prediction_rows(predictions)
    audit_rows = _audit_rows(audits)
    predicted_patients = {str(row["patient_id"]) for row in prediction_rows}
    if predicted_patients != set(analysis_patients):
        raise CP07PrimaryError("OUTER_PATIENT_COVERAGE_FAILURE")
    if len(audit_rows) != len(analysis_patients):
        raise CP07PrimaryError("OUTER_FOLD_AUDIT_COUNT_FAILURE")

    prediction_path = root / "results/tables/cp07_outer_predictions.tsv.gz"
    audit_path = root / "results/tables/cp07_outer_fold_audit.tsv"
    write_bytes(prediction_path, deterministic_gzip(tsv_bytes(prediction_rows, PREDICTION_HEADER)))
    write_bytes(audit_path, tsv_bytes(audit_rows, AUDIT_HEADER))
    result: dict[str, object] = {
        "schema_version": "boneevo.cp07.primary-prediction-manifest.v1",
        "status": "CP07_PRIMARY_PREDICTIONS_COMPLETE",
        "association_or_model_result_viewed": True,
        "primary_metric_evaluated": False,
        "analysis_seed": seed,
        "counts": {
            "analysis_patients": len(analysis_patients),
            "outer_folds": len(audits),
            "paired_patient_gene_predictions": len(prediction_rows),
            "patients_with_prediction": len(predicted_patients),
            "patient_overlap_violations": sum(record.patient_overlap_count != 0 for record in audits),
        },
        "model": {
            "family": model.get("family"),
            "penalties": list(penalties),
            "outer_validation": model.get("outer_validation"),
            "inner_validation": model.get("inner_validation"),
            "inner_folds": inner_folds,
        },
        "outputs": {
            "outer_predictions": prediction_path.relative_to(root).as_posix(),
            "outer_predictions_sha256": sha256_file(prediction_path),
            "outer_fold_audit": audit_path.relative_to(root).as_posix(),
            "outer_fold_audit_sha256": sha256_file(audit_path),
        },
    }
    manifest_path = root / "reports/checkpoints/CP07/primary_prediction_manifest.json"
    write_bytes(manifest_path, canonical_json_bytes(result))
    print(json.dumps(result, sort_keys=True), flush=True)
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("config/cp07.yaml"))
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument(
        "--predictions-only",
        action="store_true",
        help="Run the frozen outer prediction pass; primary metrics remain unevaluated.",
    )
    args = parser.parse_args()
    try:
        run_primary(args.root, args.config)
    except (CP07PrimaryError, CP07PipelineError, MolecularDataError, ValueError) as exc:
        print(json.dumps({"status": "FAIL_CP07_PRIMARY", "reason": str(exc)}, sort_keys=True))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
