#!/usr/bin/env python3
"""Run the CP07 fold-nested target availability gate without exposing target values."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
from typing import Iterable, Mapping

import yaml

from boneevo_openonly.cp06 import canonical_json_bytes, deterministic_gzip, sha256_file, tsv_bytes, write_bytes
from boneevo_openonly.cp07.io import MolecularDataError, load_molecular_data
from boneevo_openonly.cp07.target import TargetRecord, fit_outer_targets


class CP07TargetGateError(RuntimeError):
    """Fail-closed target-availability violation."""


TARGET_AUDIT_HEADER = (
    "patient_id",
    "gene_entrez_id",
    "status",
    "reason",
    "training_n",
)


def _read_gzip_tsv(path: Path) -> list[dict[str, str]]:
    with gzip.open(path, "rt", encoding="utf-8", errors="strict", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", strict=True))


def summarize_records(records: Iterable[TargetRecord], *, analysis_patient_count: int) -> dict[str, object]:
    rows = list(records)
    available = [record for record in rows if record.status == "TARGET_AVAILABLE"]
    unavailable = [record for record in rows if record.status == "TARGET_UNAVAILABLE_IN_FOLD"]
    unexpected = {record.status for record in rows} - {"TARGET_AVAILABLE", "TARGET_UNAVAILABLE_IN_FOLD"}
    if unexpected:
        raise CP07TargetGateError("TARGET_STATUS_INVALID")
    if not available:
        raise CP07TargetGateError("NO_AVAILABLE_TARGET_RECORDS")
    return {
        "counts": {
            "analysis_patients": analysis_patient_count,
            "patient_gene_records": len(rows),
            "target_available_records": len(available),
            "target_unavailable_records": len(unavailable),
            "patients_with_available_target": len({record.patient_id for record in available}),
            "genes_with_available_target": len({record.gene_entrez_id for record in available}),
        },
        "unavailable_reasons": dict(sorted(Counter(record.reason for record in unavailable).items())),
    }


def audit_targets(root: Path, config_path: Path) -> dict[str, object]:
    root = root.resolve()
    config = yaml.safe_load(config_path.resolve().read_text("utf-8"))
    if not isinstance(config, dict) or config.get("schema_version") != "boneevo.cp07.incremental-value-config.v1":
        raise CP07TargetGateError("CP07_CONFIG_INVALID")
    sources = config.get("source_files")
    if not isinstance(sources, dict):
        raise CP07TargetGateError("CP07_SOURCE_FILES_MISSING")
    start_gate_path = root / "reports/checkpoints/CP07_start/start_gate.json"
    start_gate = json.loads(start_gate_path.read_text("utf-8"))
    if start_gate.get("status") != "PASS_CP07_START_GATE" or start_gate.get("association_or_model_result_viewed") is not False:
        raise CP07TargetGateError("CP07_START_GATE_INVALID")
    backbone_path = root / str(start_gate["outputs"]["variant_occurrences"])
    if sha256_file(backbone_path) != start_gate["outputs"]["variant_occurrences_sha256"]:
        raise CP07TargetGateError("CP07_BACKBONE_DRIFT")
    backbone = _read_gzip_tsv(backbone_path)

    molecular = load_molecular_data(
        root / str(sources["rna_tpm"]),
        root / str(sources["gene_level_cna"]),
        root / str(sources["clinical_sample"]),
    )
    eligible = [row for row in backbone if row.get("primary_model_eligible") == "true"]
    mutation_patients = {row["patient_id"] for row in eligible}
    analysis_patients = tuple(sorted(mutation_patients & molecular.rna_patients & molecular.cna_patients))
    expected = int(start_gate["counts"]["rna_cna_primary_patients"])
    if len(analysis_patients) != expected:
        raise CP07TargetGateError("ANALYSIS_PATIENT_COUNT_DRIFT")

    genes_by_patient: dict[str, set[str]] = defaultdict(set)
    for row in eligible:
        if row["patient_id"] in analysis_patients:
            gene = row.get("gene_entrez_id", "")
            if not gene:
                raise CP07TargetGateError("ELIGIBLE_GENE_ID_MISSING")
            genes_by_patient[row["patient_id"]].add(gene)

    records: list[TargetRecord] = []
    min_training_n = int(config["target"]["min_complete_training_patients"])
    for held_out in analysis_patients:
        by_key = fit_outer_targets(
            molecular,
            held_out,
            analysis_patients,
            genes_by_patient[held_out],
            min_training_n=min_training_n,
        )
        records.extend(by_key.values())
    records.sort(key=lambda record: (record.patient_id, record.gene_entrez_id))
    summary = summarize_records(records, analysis_patient_count=len(analysis_patients))

    audit_rows = [
        {
            "patient_id": record.patient_id,
            "gene_entrez_id": record.gene_entrez_id,
            "status": record.status,
            "reason": record.reason,
            "training_n": record.training_n,
        }
        for record in records
    ]
    audit_path = root / "data/interim/cp07_incremental_value_v1/prepared/target_availability.tsv.gz"
    write_bytes(audit_path, deterministic_gzip(tsv_bytes(audit_rows, TARGET_AUDIT_HEADER)))
    result: dict[str, object] = {
        "schema_version": "boneevo.cp07.target-availability-gate.v1",
        "status": "PASS_CP07_TARGET_GATE",
        "association_or_model_result_viewed": False,
        "target_values_exported": False,
        "analysis_seed": config["analysis_seed"],
        **summary,
        "duplicate_gene_policy": {
            "excluded_gene_count": len(molecular.excluded_gene_reasons),
            "resolution": "DUPLICATE_GENE_CONFLICT_EXCLUDED",
        },
        "outputs": {
            "target_availability": audit_path.relative_to(root).as_posix(),
            "target_availability_sha256": sha256_file(audit_path),
        },
    }
    output_path = root / "reports/checkpoints/CP07_start/target_gate.json"
    write_bytes(output_path, canonical_json_bytes(result))
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("config/cp07.yaml"))
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    try:
        result = audit_targets(args.root, args.config)
    except (CP07TargetGateError, MolecularDataError) as exc:
        print(json.dumps({"status": "FAIL_CP07_TARGET_GATE", "reason": str(exc)}, sort_keys=True))
        return 1
    print(json.dumps(result, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
