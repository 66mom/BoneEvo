#!/usr/bin/env python3
"""Run the pre-frozen CP07-R point-estimate sensitivity set."""

from __future__ import annotations

import json
from pathlib import Path

from boneevo_openonly.cp06 import canonical_json_bytes, sha256_file, tsv_bytes, write_bytes
from boneevo_openonly.cp07.evaluate import PredictionRow, patient_delta_mae, patient_weighted_delta_mae, patient_weighted_mae_pair
from boneevo_openonly.cp07r.run import load_context, run_all_outer_folds
from boneevo_openonly.cp07r.target_bank import TargetBank


ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config/cp07r_corrective.yaml"
PRIMARY = ROOT / "data/manifests/cp07r_corrected_primary_prediction_manifest.json"


def _summary(mode: str, predictions: tuple[object, ...]) -> dict[str, object]:
    rows = tuple(
        PredictionRow(
            patient_id=row.patient_id,
            gene_entrez_id=row.gene_entrez_id,
            target=row.target,
            prediction_baseline=row.prediction_baseline,
            prediction_extended=row.prediction_extended,
        )
        for row in predictions
    )
    baseline, extended = patient_weighted_mae_pair(rows)
    patient = patient_delta_mae(rows)
    return {
        "mode": mode,
        "analysis_status": "POST_HOC_INTEGRITY_CORRECTION_SENSITIVITY",
        "patients": len(patient),
        "paired_patient_gene_rows": len(rows),
        "baseline_mae": baseline,
        "extended_mae": extended,
        "delta_mae": patient_weighted_delta_mae(rows),
        "patients_positive": sum(value > 0 for value in patient.values()),
        "patients_negative_or_zero": sum(value <= 0 for value in patient.values()),
        "historical_gate_c": "FAIL_GATE_C_IMMUTABLE",
    }


def main() -> int:
    primary = json.loads(PRIMARY.read_text("utf-8"))
    if primary.get("status") != "CP07R_CORRECTED_PREDICTIONS_COMPLETE_METRIC_NOT_EVALUATED":
        raise ValueError("cp07r_primary_manifest_invalid")
    bank_path = ROOT / primary["target_bank"]["path"]
    metadata_path = ROOT / primary["target_bank"]["metadata"]
    if sha256_file(bank_path) != primary["target_bank"]["sha256"]:
        raise ValueError("cp07r_target_bank_drift")
    context, _ = load_context(ROOT, CONFIG)
    bank = TargetBank(bank_path, metadata_path)
    modes = (
        (
            "WITHOUT_PATIENT_GENE_VARIANT_COUNT_CONTROL",
            context.occurrences,
            "combined",
            False,
            True,
        ),
        ("WITHOUT_DIRECT_CNA_REENTRY", context.occurrences, "combined", True, False),
        (
            "REMOVE_TP53_RB1",
            tuple(row for row in context.occurrences if row.gene_symbol not in {"TP53", "RB1"}),
            "combined",
            True,
            True,
        ),
        ("FORWARD_ONLY_EVO2", context.occurrences, "forward", True, True),
        ("REVERSE_COMPLEMENT_ONLY_EVO2", context.occurrences, "reverse_complement", True, True),
        (
            "STRAND_CONCORDANT_ONLY",
            tuple(row for row in context.occurrences if not row.sign_discordant),
            "combined",
            True,
            True,
        ),
    )
    rows = []
    for mode, occurrences, score, include_variant_count, include_cna in modes:
        print(f"CP07-R sensitivity: {mode}", flush=True)
        predictions, _, _, _ = run_all_outer_folds(
            context,
            bank,
            occurrences=occurrences,
            evo2_score=score,
            include_variant_count=include_variant_count,
            include_cna=include_cna,
            progress_prefix=f"CP07-R {mode}",
            collect_audits=False,
        )
        rows.append(_summary(mode, predictions))
    output = ROOT / "results/tables/cp07r_corrected_sensitivity_summary.tsv"
    write_bytes(output, tsv_bytes(rows, tuple(rows[0])))
    manifest = {
        "schema_version": "boneevo.cp07r.sensitivity-manifest.v1",
        "status": "CP07R_CORRECTED_SENSITIVITIES_COMPLETE",
        "historical_gate_c": "FAIL_GATE_C_IMMUTABLE",
        "modes": [row["mode"] for row in rows],
        "output": output.relative_to(ROOT).as_posix(),
        "output_sha256": sha256_file(output),
    }
    manifest_path = ROOT / "data/manifests/cp07r_corrective_sensitivity_manifest.json"
    write_bytes(manifest_path, canonical_json_bytes(manifest))
    print(json.dumps({"status": manifest["status"], "rows": rows}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
