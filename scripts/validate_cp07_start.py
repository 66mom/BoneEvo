#!/usr/bin/env python3
"""Validate CP07 start gates and build the outcome-blind primary occurrence table."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
import math
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import yaml

from boneevo_openonly.cp06 import canonical_json_bytes, deterministic_gzip, sha256_file, tsv_bytes, write_bytes


class CP07GateError(RuntimeError):
    """Fail-closed CP07 start-gate violation."""


BACKBONE_HEADER = (
    "patient_id",
    "sample_ids",
    "multiple_mutation_samples_for_patient",
    "gene_entrez_id",
    "gene_symbol",
    "variant_uid",
    "event_class",
    "variant_class",
    "consequence_group",
    "consequence_subclass",
    "maf_variant_classification",
    "consequence_severity_label",
    "consequence_severity",
    "disruption_score",
    "delta_fwd",
    "delta_rc",
    "strand_difference",
    "sign_discordant",
    "cadd_phred",
    "phylop100way",
    "cp06_primary_nonsplice_snv",
    "gene_mapping_status",
    "primary_model_eligible",
    "primary_ineligibility_reason",
)


def _load_config(path: Path) -> dict[str, object]:
    config = yaml.safe_load(path.read_text("utf-8"))
    if not isinstance(config, dict) or config.get("schema_version") != "boneevo.cp07.incremental-value-config.v1":
        raise CP07GateError("CP07_CONFIG_INVALID")
    return config


def _read_tsv(path: Path, *, compressed: bool = False) -> list[dict[str, str]]:
    if compressed:
        handle_context = gzip.open(path, "rt", encoding="utf-8", errors="strict", newline="")
    else:
        handle_context = path.open("r", encoding="utf-8", errors="strict", newline="")
    with handle_context as handle:
        return list(csv.DictReader(handle, delimiter="\t", strict=True))


def _unique_index(rows: Iterable[Mapping[str, str]], key: str, label: str) -> dict[str, Mapping[str, str]]:
    result: dict[str, Mapping[str, str]] = {}
    for row in rows:
        value = row.get(key, "").strip()
        if not value or value in result:
            raise CP07GateError(f"{label}_KEY_INVALID_OR_DUPLICATE")
        result[value] = row
    return result


def _as_bool(value: str) -> bool:
    normalized = value.strip().lower()
    if normalized in {"true", "1"}:
        return True
    if normalized in {"false", "0"}:
        return False
    raise CP07GateError("BOOLEAN_VALUE_INVALID")


def _finite_number(row: Mapping[str, str], field: str) -> float:
    try:
        value = float(row.get(field, ""))
    except ValueError as exc:
        raise CP07GateError(f"PRIMARY_UNIVERSAL_PREDICTOR_MISSING:{field}") from exc
    if not math.isfinite(value):
        raise CP07GateError(f"PRIMARY_UNIVERSAL_PREDICTOR_MISSING:{field}")
    return value


def construct_snv_uid(row: Mapping[str, str]) -> str:
    chrom = row.get("Chromosome", "").strip()
    if chrom.lower().startswith("chr"):
        chrom = chrom[3:]
    chrom = "MT" if chrom.upper() in {"M", "MT"} else chrom.upper()
    pos = row.get("Start_Position", "").strip()
    ref = row.get("Reference_Allele", "").strip().upper()
    alt = row.get("Tumor_Seq_Allele2", "").strip().upper()
    if chrom not in {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}:
        raise CP07GateError("MAF_CHROMOSOME_INVALID")
    if not pos.isdigit() or int(pos) < 1 or len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
        raise CP07GateError("MAF_RECORD_NOT_SUPPORTED_SNV")
    return f"GRCh38.d1.vd1:{chrom}:{int(pos)}:{ref}:{alt}"


def resolve_variant_gene(rows: Sequence[Mapping[str, str]]) -> str:
    values = {
        (row.get("Entrez_Gene_Id") or row.get("Gene") or "").strip()
        for row in rows
        if (row.get("Entrez_Gene_Id") or row.get("Gene") or "").strip() not in {"", "0"}
    }
    if len(values) > 1:
        raise CP07GateError("GENE_MAPPING_CONFLICT:" + ";".join(sorted(values)))
    return next(iter(values), "")


def _is_primary(row: Mapping[str, str]) -> bool:
    return _as_bool(row.get("cp06_primary_nonsplice_snv", "false"))


def _validate_primary_membership(row: Mapping[str, str]) -> None:
    if row.get("event_class") != "SNV":
        raise CP07GateError("PRIMARY_NONSNV_LEAKAGE")
    if _as_bool(row.get("cp06_splice_guarded", "false")) or row.get("variant_class") == "SPLICE_SNV":
        raise CP07GateError("PRIMARY_SPLICE_LEAKAGE")


def _primary_predictor_ineligibility(row: Mapping[str, str]) -> list[str]:
    if row.get("event_class") != "SNV" or row.get("evo2_status") != "PASS":
        raise CP07GateError("PRIMARY_EVO2_INVALID")
    _finite_number(row, "disruption_score")
    required = (
        ("cadd_phred", "cadd_status", "CADD_UNSUPPORTED"),
        ("phylop100way", "phylop_status", "PHYLOP_UNSUPPORTED"),
        ("consequence_severity", "consequence_severity_status", "CONSEQUENCE_UNSUPPORTED"),
    )
    reasons: list[str] = []
    for field, status, reason in required:
        if row.get(status) != "SCORED":
            reasons.append(reason)
            continue
        try:
            _finite_number(row, field)
        except CP07GateError:
            reasons.append(reason)
    return reasons


def build_occurrence_backbone_rows(
    *,
    union_rows: Sequence[Mapping[str, str]],
    membership_by_uid: Mapping[str, Mapping[str, str]],
    predictor_by_uid: Mapping[str, Mapping[str, str]],
    gene_by_uid: Mapping[str, str],
) -> list[dict[str, str]]:
    primary_uids = {uid for uid, row in membership_by_uid.items() if _is_primary(row)}
    for uid in primary_uids:
        _validate_primary_membership(membership_by_uid[uid])
        predictor = predictor_by_uid.get(uid)
        if predictor is None:
            raise CP07GateError(f"PRIMARY_PREDICTOR_ROW_MISSING:{uid}")
        _primary_predictor_ineligibility(predictor)

    result: list[dict[str, str]] = []
    seen: set[tuple[str, str]] = set()
    for union in union_rows:
        uid = union.get("variant_id", "").strip()
        if uid not in primary_uids:
            continue
        patient = union.get("patient_id", "").strip()
        if not patient:
            raise CP07GateError("PATIENT_ID_MISSING")
        key = (patient, uid)
        if key in seen:
            raise CP07GateError("PATIENT_VARIANT_DUPLICATE")
        seen.add(key)
        gene = gene_by_uid.get(uid, "")
        membership = membership_by_uid[uid]
        predictor = predictor_by_uid[uid]
        reasons = _primary_predictor_ineligibility(predictor)
        if not gene:
            reasons.append("GENE_UNMAPPED")
        result.append(
            {
                "patient_id": patient,
                "sample_ids": union.get("sample_ids", ""),
                "multiple_mutation_samples_for_patient": union.get("multiple_mutation_samples_for_patient", ""),
                "gene_entrez_id": gene,
                "gene_symbol": predictor.get("gene", ""),
                "variant_uid": uid,
                "event_class": membership.get("event_class", ""),
                "variant_class": membership.get("variant_class", ""),
                "consequence_group": membership.get("consequence_group", ""),
                "consequence_subclass": predictor.get("consequence_subclass", ""),
                "maf_variant_classification": predictor.get("maf_variant_classification", ""),
                "consequence_severity_label": predictor.get("consequence_severity_label", ""),
                "consequence_severity": predictor.get("consequence_severity", ""),
                "disruption_score": predictor.get("disruption_score", ""),
                "delta_fwd": predictor.get("delta_fwd", ""),
                "delta_rc": predictor.get("delta_rc", ""),
                "strand_difference": predictor.get("strand_difference", ""),
                "sign_discordant": predictor.get("sign_discordant", ""),
                "cadd_phred": predictor.get("cadd_phred", ""),
                "phylop100way": predictor.get("phylop100way", ""),
                "cp06_primary_nonsplice_snv": membership.get("cp06_primary_nonsplice_snv", ""),
                "gene_mapping_status": "MAPPED" if gene else "UNMAPPED",
                "primary_model_eligible": "false" if reasons else "true",
                "primary_ineligibility_reason": ";".join(reasons),
            }
        )
    return sorted(result, key=lambda row: (row["patient_id"], row["gene_entrez_id"], row["variant_uid"]))


def _verify_input_lock(root: Path, path: Path) -> dict[str, object]:
    manifest = json.loads(path.read_text("utf-8"))
    if manifest.get("seed") != 20260820:
        raise CP07GateError("INPUT_LOCK_SEED_INVALID")
    files = manifest.get("files")
    if not isinstance(files, dict) or not files:
        raise CP07GateError("INPUT_LOCK_INVALID")
    for relative, entry in files.items():
        if not isinstance(relative, str) or not isinstance(entry, dict):
            raise CP07GateError("INPUT_LOCK_INVALID")
        source = root / relative
        if not source.is_file() or source.is_symlink():
            raise CP07GateError(f"INPUT_LOCK_FILE_MISSING_OR_UNSAFE:{relative}")
        if sha256_file(source) != entry.get("sha256"):
            raise CP07GateError(f"INPUT_LOCK_DRIFT:{relative}")
    return manifest


def _read_cbio_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", errors="strict", newline="") as handle:
        lines = [line for line in handle if not line.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t", strict=True))


def _matrix_axis_and_duplicate_audit(path: Path) -> tuple[list[str], dict[str, int], set[str]]:
    with path.open("r", encoding="utf-8", errors="strict", newline="") as handle:
        reader = csv.reader((line for line in handle if not line.startswith("#")), delimiter="\t", strict=True)
        try:
            header = next(reader)
        except StopIteration as exc:
            raise CP07GateError("MOLECULAR_MATRIX_EMPTY") from exc
        if len(header) < 2 or header[0] != "Entrez_Gene_Id" or len(set(header[1:])) != len(header) - 1:
            raise CP07GateError("MOLECULAR_MATRIX_AXIS_INVALID")
        first_by_gene: dict[str, tuple[str, ...]] = {}
        duplicate_equal = 0
        duplicate_conflict = 0
        conflicting_gene_ids: set[str] = set()
        row_count = 0
        for values in reader:
            row_count += 1
            if len(values) != len(header):
                raise CP07GateError("MOLECULAR_MATRIX_ROW_WIDTH_INVALID")
            gene, payload = values[0], tuple(values[1:])
            if gene in first_by_gene:
                if first_by_gene[gene] == payload:
                    duplicate_equal += 1
                else:
                    duplicate_conflict += 1
                    conflicting_gene_ids.add(gene)
            else:
                first_by_gene[gene] = payload
    return header[1:], {
        "rows": row_count,
        "unique_gene_ids": len(first_by_gene),
        "duplicate_equal_rows": duplicate_equal,
        "duplicate_conflicting_rows": duplicate_conflict,
    }, conflicting_gene_ids


def _maf_gene_index(path: Path, primary_uids: set[str]) -> tuple[dict[str, str], Counter[str]]:
    rows_by_uid: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in _read_cbio_rows(path):
        try:
            uid = construct_snv_uid(row)
        except CP07GateError as exc:
            if str(exc) == "MAF_RECORD_NOT_SUPPORTED_SNV":
                continue
            raise
        if uid in primary_uids:
            rows_by_uid[uid].append(row)
    gene_by_uid = {uid: resolve_variant_gene(rows) for uid, rows in rows_by_uid.items()}
    status = Counter(
        "MAPPED" if gene_by_uid.get(uid) else "UNMAPPED" if uid in rows_by_uid else "MAF_ROW_MISSING"
        for uid in primary_uids
    )
    return gene_by_uid, status


def _validate_official_ids(
    union_rows: Sequence[Mapping[str, str]],
    sample_mapping_rows: Sequence[Mapping[str, str]],
    clinical_rows: Sequence[Mapping[str, str]],
) -> dict[str, int]:
    sample_map = _unique_index(sample_mapping_rows, "mutation_sample_id", "PATIENT_SAMPLE_MAPPING")
    clinical_map = _unique_index(clinical_rows, "SAMPLE_ID", "CLINICAL_SAMPLE")
    checked = 0
    for row in union_rows:
        patient = row.get("patient_id", "")
        sample_ids = [value for value in row.get("sample_ids", "").split(";") if value]
        if not sample_ids:
            raise CP07GateError("PATIENT_VARIANT_SAMPLE_IDS_MISSING")
        for sample in sample_ids:
            mapping = sample_map.get(sample)
            if mapping is None or mapping.get("mapping_status") != "PASS" or mapping.get("patient_id") != patient:
                raise CP07GateError("OFFICIAL_PATIENT_SAMPLE_MAPPING_INVALID")
            clinical = clinical_map.get(sample)
            if clinical is None or clinical.get("PATIENT_ID") != patient:
                raise CP07GateError("CLINICAL_PATIENT_SAMPLE_MAPPING_INVALID")
            checked += 1
    return {"official_sample_links_checked": checked, "mutation_samples": len(sample_map), "clinical_samples": len(clinical_map)}


def validate_start(root: Path, config_path: Path) -> dict[str, object]:
    root = root.resolve()
    config = _load_config(config_path.resolve())
    sources = config.get("source_files")
    if not isinstance(sources, dict):
        raise CP07GateError("CP07_SOURCE_FILES_MISSING")
    input_lock = root / "data/manifests/cp07_input_manifest.lock.json"
    lock = _verify_input_lock(root, input_lock)

    cp06 = json.loads((root / str(sources["cp06_final_acceptance"])).read_text("utf-8"))
    if cp06.get("decision") != "PASS_CP07_READY" or cp06.get("cp07_started") is not False:
        raise CP07GateError("CP06_ACCEPTANCE_INVALID")

    membership_rows = _read_tsv(root / str(sources["variant_membership"]), compressed=True)
    predictor_rows = _read_tsv(root / str(sources["predictor_matrix"]), compressed=True)
    union_rows = _read_tsv(root / str(sources["patient_variant_union"]), compressed=True)
    sample_mapping_rows = _read_tsv(root / str(sources["patient_sample_mapping"]))
    clinical_rows = _read_cbio_rows(root / str(sources["clinical_sample"]))
    membership = _unique_index(membership_rows, "variant_uid", "VARIANT_MEMBERSHIP")
    predictors = _unique_index(predictor_rows, "variant_uid", "PREDICTOR_MATRIX")
    primary_uids = {uid for uid, row in membership.items() if _is_primary(row)}
    expected_primary = int(config["population"]["primary_variant_count"])  # type: ignore[index]
    if len(primary_uids) != expected_primary:
        raise CP07GateError("PRIMARY_VARIANT_COUNT_MISMATCH")

    gene_by_uid, gene_status = _maf_gene_index(root / str(sources["mutations"]), primary_uids)
    backbone = build_occurrence_backbone_rows(
        union_rows=union_rows,
        membership_by_uid=membership,
        predictor_by_uid=predictors,
        gene_by_uid=gene_by_uid,
    )
    if {row["variant_uid"] for row in backbone} != primary_uids:
        raise CP07GateError("PRIMARY_OCCURRENCE_COVERAGE_MISMATCH")
    id_audit = _validate_official_ids(union_rows, sample_mapping_rows, clinical_rows)

    rna_axis, rna_audit, rna_conflicting_genes = _matrix_axis_and_duplicate_audit(root / str(sources["rna_tpm"]))
    cna_axis, cna_audit, cna_conflicting_genes = _matrix_axis_and_duplicate_audit(root / str(sources["gene_level_cna"]))
    clinical_by_sample = _unique_index(clinical_rows, "SAMPLE_ID", "CLINICAL_SAMPLE")
    for sample in set(rna_axis) | set(cna_axis):
        if sample not in clinical_by_sample:
            raise CP07GateError("MOLECULAR_SAMPLE_NOT_IN_CLINICAL_DICTIONARY")
    rna_patients = {clinical_by_sample[sample]["PATIENT_ID"] for sample in rna_axis}
    cna_patients = {clinical_by_sample[sample]["PATIENT_ID"] for sample in cna_axis}
    backbone_patients = {row["patient_id"] for row in backbone}
    eligible_backbone = [row for row in backbone if row["primary_model_eligible"] == "true"]
    if not eligible_backbone:
        raise CP07GateError("NO_PREDICTOR_ELIGIBLE_PRIMARY_RECORDS")
    eligible_backbone_patients = {row["patient_id"] for row in eligible_backbone}
    molecular_primary_patients = eligible_backbone_patients & rna_patients & cna_patients
    ineligibility_reasons = Counter(
        reason
        for row in backbone
        for reason in row["primary_ineligibility_reason"].split(";")
        if reason
    )

    output_path = root / "data/interim/cp07_incremental_value_v1/prepared/variant_occurrences.tsv.gz"
    write_bytes(output_path, deterministic_gzip(tsv_bytes(backbone, BACKBONE_HEADER)))
    result: dict[str, object] = {
        "schema_version": "boneevo.cp07.start-gate.v1",
        "status": "PASS_CP07_START_GATE",
        "cp07_started": True,
        "outcome_linked_data_inspected": True,
        "association_or_model_result_viewed": False,
        "analysis_seed": config["analysis_seed"],
        "source_commit": "288455b",
        "input_lock": {
            "path": input_lock.relative_to(root).as_posix(),
            "file_count": len(lock["files"]),
            "verified": True,
        },
        "counts": {
            "cp06_primary_nonsplice_snv": len(primary_uids),
            "gene_mapped_primary_variants": gene_status["MAPPED"],
            "gene_unmapped_primary_variants": gene_status["UNMAPPED"],
            "maf_missing_primary_variants": gene_status["MAF_ROW_MISSING"],
            "primary_occurrence_rows": len(backbone),
            "primary_occurrence_patients": len(backbone_patients),
            "predictor_eligible_occurrence_rows": len(eligible_backbone),
            "predictor_eligible_occurrence_patients": len(eligible_backbone_patients),
            "rna_samples": len(rna_axis),
            "cna_samples": len(cna_axis),
            "rna_cna_primary_patients": len(molecular_primary_patients),
        },
        "id_audit": id_audit,
        "primary_ineligibility_reasons": dict(sorted(ineligibility_reasons.items())),
        "rna_axis_audit": rna_audit,
        "cna_axis_audit": cna_audit,
        "molecular_duplicate_gene_exclusions": {
            "rna_conflicting_gene_count": len(rna_conflicting_genes),
            "cna_conflicting_gene_count": len(cna_conflicting_genes),
            "union_conflicting_gene_count": len(rna_conflicting_genes | cna_conflicting_genes),
            "resolution": "EXCLUDE_AFFECTED_GENE_NO_ARBITRARY_ROW_SELECTION",
        },
        "technical_covariates": [],
        "prohibitions": {
            "splice_primary": True,
            "nonsnv_pooled": True,
            "survival_modelling": True,
            "cloud_resources": True,
        },
        "outputs": {
            "variant_occurrences": output_path.relative_to(root).as_posix(),
            "variant_occurrences_sha256": sha256_file(output_path),
        },
    }
    report = root / "reports/checkpoints/CP07_start/start_gate.json"
    write_bytes(report, canonical_json_bytes(result))
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("config/cp07.yaml"))
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    try:
        result = validate_start(args.root, args.config)
    except CP07GateError as exc:
        print(json.dumps({"status": "FAIL_CP07_START_GATE", "reason": str(exc)}, sort_keys=True))
        return 1
    print(json.dumps(result, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
