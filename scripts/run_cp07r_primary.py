#!/usr/bin/env python3
"""Generate corrected CP07-R outer predictions without evaluating their effect."""

from __future__ import annotations

import json
import math
from pathlib import Path

from boneevo_openonly.cp06 import canonical_json_bytes, deterministic_gzip, sha256_file, tsv_bytes, write_bytes
from boneevo_openonly.cp07r.run import load_context, run_all_outer_folds
from boneevo_openonly.cp07r.target_bank import TargetBank, build_split_specs, build_target_bank


ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config/cp07r_corrective.yaml"
FREEZE = ROOT / "data/manifests/cp07r_corrective_pre_run_freeze.json"


def _validate_freeze() -> dict[str, object]:
    value = json.loads(FREEZE.read_text("utf-8"))
    if (
        value.get("selected_route") != "ROUTE_A_CP07R_CORRECTIVE_REANALYSIS"
        or value.get("selection_frozen_before_corrected_results") is not True
        or value.get("historical_gate_c") != "FAIL_GATE_C_IMMUTABLE"
    ):
        raise ValueError("cp07r_pre_run_freeze_invalid")
    for relative, expected in value["artifact_sha256"].items():
        if sha256_file(ROOT / relative) != expected:
            raise ValueError(f"cp07r_frozen_artifact_drift:{relative}")
    return value


def main() -> int:
    freeze = _validate_freeze()
    output = ROOT / "results/tables/cp07r_corrected_patient_predictions.tsv.gz"
    if output.exists():
        raise ValueError("cp07r_primary_output_exists")
    context, _ = load_context(ROOT, CONFIG)
    genes = tuple(sorted({row.gene_entrez_id for row in context.occurrences}))
    specs = build_split_specs(context.patients, seed=context.seed, inner_folds=context.inner_folds)
    work = ROOT / "work/cp07r_corrective"
    bank_path = work / "cp07r_crossfit_target_bank.npy"
    bank_metadata_path = work / "cp07r_crossfit_target_bank.json"
    bank_metadata = build_target_bank(
        context.molecular,
        context.patients,
        genes,
        specs,
        min_training_n=context.min_training_n,
        bank_path=bank_path,
        metadata_path=bank_metadata_path,
    )
    predictions, folds, targets, weights = run_all_outer_folds(
        context,
        TargetBank(bank_path, bank_metadata_path),
        progress_prefix="CP07-R primary",
    )
    if any(row.patient_overlap_count for row in folds):
        raise ValueError("cp07r_outer_overlap")
    if any(row.self_target_inclusion_violations for row in targets):
        raise ValueError("cp07r_target_self_inclusion")
    if any(row.validation_rna_isolation_violations for row in targets):
        raise ValueError("cp07r_target_validation_leakage")
    if any(not math.isclose(row.patient_weight_sum, 1.0, abs_tol=1e-12) for row in weights):
        raise ValueError("cp07r_patient_weight_failure")

    prediction_rows = [
        {
            "patient_id": row.patient_id,
            "gene_entrez_id": row.gene_entrez_id,
            "target": row.target,
            "prediction_baseline": row.prediction_baseline,
            "prediction_extended": row.prediction_extended,
            "abs_error_baseline": abs(row.target - row.prediction_baseline),
            "abs_error_extended": abs(row.target - row.prediction_extended),
            "baseline_penalty": row.baseline_penalty,
            "extended_penalty": row.extended_penalty,
            "patient_gene_variant_count": row.patient_gene_variant_count,
            "log1p_patient_gene_variant_count": math.log1p(row.patient_gene_variant_count),
        }
        for row in sorted(predictions, key=lambda item: (item.patient_id, item.gene_entrez_id))
    ]
    prediction_header = tuple(prediction_rows[0])
    write_bytes(output, deterministic_gzip(tsv_bytes(prediction_rows, prediction_header)))

    fold_path = ROOT / "results/tables/cp07r_corrected_fold_registry.tsv"
    fold_rows = [row.__dict__ for row in folds]
    write_bytes(fold_path, tsv_bytes(fold_rows, tuple(fold_rows[0])))
    target_path = ROOT / "results/tables/cp07r_corrected_target_crossfit_audit.tsv"
    target_rows = [row.__dict__ for row in targets]
    write_bytes(target_path, tsv_bytes(target_rows, tuple(target_rows[0])))
    weight_path = ROOT / "results/tables/cp07r_corrected_patient_weight_audit.tsv"
    weight_rows = [row.__dict__ for row in weights]
    write_bytes(weight_path, tsv_bytes(weight_rows, tuple(weight_rows[0])))
    variant_path = ROOT / "results/tables/cp07r_corrected_variant_count_audit.tsv"
    write_bytes(
        variant_path,
        tsv_bytes(
            (
                {
                    "patient_id": row["patient_id"],
                    "gene_entrez_id": row["gene_entrez_id"],
                    "eligible_variant_count": row["patient_gene_variant_count"],
                    "log1p_eligible_variant_count": row["log1p_patient_gene_variant_count"],
                    "included_in_baseline": "true",
                    "included_in_extended": "true",
                }
                for row in prediction_rows
            ),
            (
                "patient_id",
                "gene_entrez_id",
                "eligible_variant_count",
                "log1p_eligible_variant_count",
                "included_in_baseline",
                "included_in_extended",
            ),
        ),
    )

    universe_path = ROOT / "data/manifests/cp07r_fixed_universe.tsv.gz"
    write_bytes(
        universe_path,
        deterministic_gzip(
            tsv_bytes(
                (
                    {"patient_id": row["patient_id"], "gene_entrez_id": row["gene_entrez_id"]}
                    for row in prediction_rows
                ),
                ("patient_id", "gene_entrez_id"),
            )
        ),
    )
    manifest = {
        "schema_version": "boneevo.cp07r.primary-prediction-manifest.v1",
        "status": "CP07R_CORRECTED_PREDICTIONS_COMPLETE_METRIC_NOT_EVALUATED",
        "route": freeze["selected_route"],
        "analysis_status": "POST_HOC_INTEGRITY_CORRECTION",
        "corrected_metric_evaluated": False,
        "historical_gate_c": "FAIL_GATE_C_IMMUTABLE",
        "counts": {
            "patients": len(context.patients),
            "outer_folds": len(folds),
            "predictions": len(prediction_rows),
            "target_audit_rows": len(target_rows),
            "weight_audit_rows": len(weight_rows),
            "fixed_universe_rows": len(prediction_rows),
        },
        "target_bank": {
            "path": bank_path.relative_to(ROOT).as_posix(),
            "sha256": sha256_file(bank_path),
            "metadata": bank_metadata_path.relative_to(ROOT).as_posix(),
            "metadata_sha256": sha256_file(bank_metadata_path),
            "shape": bank_metadata["shape"],
        },
        "outputs": {},
    }
    for label, path in {
        "predictions": output,
        "fold_registry": fold_path,
        "target_crossfit_audit": target_path,
        "patient_weight_audit": weight_path,
        "variant_count_audit": variant_path,
        "fixed_universe": universe_path,
    }.items():
        manifest["outputs"][label] = path.relative_to(ROOT).as_posix()
        manifest["outputs"][f"{label}_sha256"] = sha256_file(path)
    manifest_path = ROOT / "data/manifests/cp07r_corrected_primary_prediction_manifest.json"
    write_bytes(manifest_path, canonical_json_bytes(manifest))
    print(json.dumps({"status": manifest["status"], "counts": manifest["counts"]}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
