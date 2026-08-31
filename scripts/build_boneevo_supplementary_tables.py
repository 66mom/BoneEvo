#!/usr/bin/env python3
"""Build submission tables from frozen BoneEvo artifacts only.

This is a deterministic packaging script.  It does not fit a model, define a
new endpoint, or perform a new statistical test.  Five CP05/CP06 files that
were intentionally ignored in the original development worktree are admitted
only after their frozen closeout SHA-256 values have been verified.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
from pathlib import Path
from typing import Iterable


EXTERNAL_FROZEN = {
    "results/tables/cp05_5_reference_scoring_concordance.tsv.gz":
        "8af0b9564bc1085feb459cd53fedf90e3368571c07dc0f6144d0b13189d8f29b",
    "results/tables/cp05b_independent_context_audit.tsv.gz":
        "fbac42697f2ddaa7be884cb55dcb228bc9b95ec8dd4895c685c71615207ef331",
    "results/tables/cp05b_independent_score_recalculation.tsv.gz":
        "449382f519171b0a2b542ef8e33c7fd042730bc82e21df4ee161cf0bdda81d10",
    "results/tables/cp06_bootstrap_uncertainty.tsv":
        "208887ee7b7cf4877594ad10284c4e2877a0a5ac3f205ec9fc00b61d0e921eb5",
    "results/tables/cp06_topk_null_calibration.tsv":
        "09094f53a9280f0cd792dbfeb30a253178dfb0ef584b9d4c4d9655c3e841e375",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("r", encoding="utf-8", newline="")


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def write_tsv(path: Path, fields: list[str], rows: Iterable[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        raw = io.BytesIO()
        with io.TextIOWrapper(
            gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0),
            encoding="utf-8",
            newline="",
        ) as text:
            writer = csv.DictWriter(text, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        path.write_bytes(raw.getvalue())
    else:
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


def copy_tsv(source: Path, destination: Path) -> None:
    fields, rows = read_tsv(source)
    write_tsv(destination, fields, rows)


def verify_external(source_root: Path) -> None:
    failures = []
    for rel, expected in EXTERNAL_FROZEN.items():
        path = source_root / rel
        actual = sha256(path) if path.is_file() else "MISSING"
        if actual != expected:
            failures.append(f"{rel}: expected {expected}, observed {actual}")
    if failures:
        raise SystemExit("Frozen external source verification failed:\n" + "\n".join(failures))


def materialize_frozen_inputs(repo: Path, source_root: Path) -> Path:
    """Vendor the minimal verified derived inputs needed for a clean rerun."""
    local_root = repo / "supplementary" / "source_data" / "frozen_inputs"
    missing_local = [rel for rel in EXTERNAL_FROZEN if not (local_root / rel).is_file()]
    if missing_local:
        verify_external(source_root)
        for rel in missing_local:
            source = source_root / rel
            destination = local_root / rel
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(source.read_bytes())
    verify_external(local_root)
    return local_root


def build(repo: Path, source_root: Path) -> list[Path]:
    frozen_input_root = materialize_frozen_inputs(repo, source_root)
    out = repo / "supplementary" / "tables"
    out.mkdir(parents=True, exist_ok=True)
    created: list[Path] = []

    mappings = [
        (repo / "results/tables/cp06_variant_set_membership.tsv.gz",
         out / "Supplementary_Table_S1_variant_inclusion_exclusion_ledger.tsv.gz"),
        (repo / "results/tables/cp05b_data_dictionary.tsv",
         out / "Supplementary_Table_S2_score_schema_data_dictionary.tsv"),
        (repo / "results/figures/cp07_resource_pivot/source_data/figure3_coverage.tsv",
         out / "Supplementary_Table_S6_comparator_coverage_and_missingness.tsv"),
        (frozen_input_root / "results/tables/cp06_bootstrap_uncertainty.tsv",
         out / "Supplementary_Table_S7_common_subset_rank_correlations.tsv"),
        (frozen_input_root / "results/tables/cp06_topk_null_calibration.tsv",
         out / "Supplementary_Table_S8_top5_top10_matched_null.tsv"),
        (repo / "results/tables/cp06_discordant_unique_variants.tsv.gz",
         out / "Supplementary_Table_S9_outcome_blind_discordant_hypotheses.tsv.gz"),
        (repo / "results/tables/cp07_robustness.tsv",
         out / "Supplementary_Table_S12_cp07_robustness_registry.tsv"),
    ]
    for source, destination in mappings:
        copy_tsv(source, destination)
        created.append(destination)

    # S10: retain every frozen outer-fold value while replacing public TARGET
    # barcodes with deterministic manuscript plot labels.  The labels carry no
    # crosswalk and are presentation identifiers only; the frozen source hash
    # remains available in the provenance manifest.
    s10_fields, s10_rows = read_tsv(repo / "results/tables/cp07_outer_fold_audit.tsv")
    source_patient_ids = sorted({row["held_out_patient"] for row in s10_rows})
    if len(source_patient_ids) != 65 or len(s10_rows) != 65:
        raise SystemExit("Expected one CP07 outer-fold row for each of 65 patients")
    patient_alias = {
        source_id: f"P{index:03d}"
        for index, source_id in enumerate(source_patient_ids, start=1)
    }
    sanitized_s10_rows = []
    for row in s10_rows:
        sanitized = dict(row)
        sanitized["held_out_patient"] = patient_alias[row["held_out_patient"]]
        sanitized_s10_rows.append(sanitized)
    destination = out / "Supplementary_Table_S10_cp07_outer_fold_audit.tsv"
    write_tsv(destination, s10_fields, sanitized_s10_rows)
    created.append(destination)

    # S3: row-level frozen technical controls in one normalized table.
    _, brca = read_tsv(repo / "results/figures/cp07_resource_pivot/source_data/figure2_brca1_controls.tsv")
    _, concordance = read_tsv(frozen_input_root / "results/tables/cp05_5_reference_scoring_concordance.tsv.gz")
    fields = [
        "technical_test", "record_id", "group_or_class", "mean_delta",
        "delta_fwd", "delta_rc", "manual_canonical_abs_difference", "status",
    ]
    rows = [
        {
            "technical_test": "BRCA1_DIRECTION_CONTROL",
            "record_id": r["panel_id"],
            "group_or_class": r["group"],
            "mean_delta": r["mean_delta"],
            "delta_fwd": r["delta_fwd"],
            "delta_rc": r["delta_rc"],
            "manual_canonical_abs_difference": "",
            "status": "FROZEN_CONTROL",
        }
        for r in brca
    ]
    rows.extend(
        {
            "technical_test": "CANONICAL_AND_REPEAT_CONCORDANCE",
            "record_id": r["variant_id"],
            "group_or_class": r["variant_class"],
            "mean_delta": r["existing_mean_delta"],
            "delta_fwd": r["existing_delta_fwd"],
            "delta_rc": r["existing_delta_rc"],
            "manual_canonical_abs_difference": r["abs_diff_manual_canonical_mean_delta"],
            "status": r.get("status", "PASS"),
        }
        for r in concordance
    )
    destination = out / "Supplementary_Table_S3_technical_controls.tsv"
    write_tsv(destination, fields, rows)
    created.append(destination)

    # S4: join the independent non-SNV context and score audits by variant UID.
    context_fields, context = read_tsv(frozen_input_root / "results/tables/cp05b_independent_context_audit.tsv.gz")
    score_fields, score = read_tsv(frozen_input_root / "results/tables/cp05b_independent_score_recalculation.tsv.gz")
    score_by_uid = {r["variant_uid"]: r for r in score}
    appended = [f"score_{f}" for f in score_fields if f not in {"variant_uid", "panel_id"}]
    rows = []
    for r in context:
        s = score_by_uid.get(r["variant_uid"])
        if s is None:
            raise SystemExit(f"Missing independent score audit for {r['variant_uid']}")
        merged = dict(r)
        merged.update({f"score_{f}": s[f] for f in score_fields if f not in {"variant_uid", "panel_id"}})
        rows.append(merged)
    destination = out / "Supplementary_Table_S4_nonSNV_context_and_score_audit.tsv.gz"
    write_tsv(destination, context_fields + appended, rows)
    created.append(destination)

    # S5: source/version/license roles, transcribed from frozen manifests.
    destination = out / "Supplementary_Table_S5_comparator_source_version_license.tsv"
    fields = ["predictor", "version_build", "delivery", "license_or_terms", "scope", "status", "frozen_source"]
    rows = [
        {"predictor": "CADD", "version_build": "v1.7 / GRCh38", "delivery": "official exact-SNV lookup", "license_or_terms": "FREE_NON_COMMERCIAL_APPLICATIONS", "scope": "3900 SNVs", "status": "ACQUIRED", "frozen_source": "reports/checkpoints/CP06_benchmark/final_acceptance_manifest.json"},
        {"predictor": "phyloP100way", "version_build": "UCSC hg38; dataTime 2015-05-08T16:02:02", "delivery": "official UCSC REST exact interval", "license_or_terms": "UCSC_FREELY_AVAILABLE_FOR_PUBLIC_USE", "scope": "exact-base SNV primary; deletion interval and insertion anchor secondary", "status": "ACQUIRED", "frozen_source": "reports/checkpoints/CP06_closeout/phylop_non_snv_interpretation.md"},
        {"predictor": "AlphaMissense", "version_build": "v3 / hg38 GENCODE v32 canonical", "delivery": "official HTTPS file", "license_or_terms": "CC-BY-NC-SA-4.0 file-embedded notice", "scope": "complete-case canonical missense only; no imputation", "status": "ACQUIRED", "frozen_source": "reports/checkpoints/CP06_benchmark/final_acceptance_manifest.json"},
        {"predictor": "SIFT", "version_build": "deposited TARGET-OS annotation; package header Genome Nexus 1.0.2 / mskcc; exact SIFT/VEP/database release not exposed", "delivery": "open cBioPortal TARGET-OS MAF prediction(score) field", "license_or_terms": "source repository terms; no independent redistribution claim", "scope": "missense only; per deposited record; no transcript remapping or imputation; syntactically valid low-confidence labels retained", "status": "SOURCE_ANNOTATION_QUALIFIED", "frozen_source": "reports/checkpoints/BoneEvo_manuscript_v2/sift_polyphen_provenance_audit.md"},
        {"predictor": "PolyPhen-2", "version_build": "deposited TARGET-OS annotation; package header Genome Nexus 1.0.2 / mskcc; exact PolyPhen-2/VEP/database release not exposed", "delivery": "open cBioPortal TARGET-OS MAF prediction(score) field", "license_or_terms": "source repository terms; no independent redistribution claim", "scope": "missense only; per deposited record; no transcript remapping or imputation; two unknown(0) records retained", "status": "SOURCE_ANNOTATION_QUALIFIED", "frozen_source": "reports/checkpoints/BoneEvo_manuscript_v2/sift_polyphen_provenance_audit.md"},
        {"predictor": "SpliceAI", "version_build": "v1.3.1 precomputed / GRCh38", "delivery": "official files required BaseSpace access", "license_or_terms": "FREE_ACADEMIC_AND_NOT_FOR_PROFIT_USE", "scope": "115 splice-related variants", "status": "NOT_ACQUIRED_LOGIN_REQUIRED; 0/115", "frozen_source": "reports/checkpoints/CP06_benchmark/final_acceptance_manifest.json"},
        {"predictor": "PRIMARY_NON_SPLICE_SNV_DENOMINATOR", "version_build": "3900 accepted SNVs - 107 SPLICE_SNV records = 3793", "delivery": "deterministic membership-ledger flow", "license_or_terms": "NOT_APPLICABLE_DERIVED_COUNT", "scope": "primary CADD/phyloP pooled benchmark and CP07 model-entry backbone", "status": "FROZEN_DENOMINATOR", "frozen_source": "results/tables/cp06_variant_set_membership.tsv.gz"},
    ]
    write_tsv(destination, fields, rows)
    created.append(destination)

    # S11: preserve all frozen resampling draws in a common two-column schema.
    rows = []
    for kind, source in [
        ("PATIENT_BOOTSTRAP", repo / "results/tables/cp07_patient_bootstrap.tsv.gz"),
        ("ORDINARY_PATIENT_LABEL_PERMUTATION", repo / "results/tables/cp07_patient_permutations.tsv.gz"),
        ("BURDEN_STRATIFIED_PATIENT_LABEL_PERMUTATION", repo / "results/tables/cp07_patient_permutations_burden_stratified.tsv.gz"),
    ]:
        _, source_rows = read_tsv(source)
        for r in source_rows:
            rows.append({
                "resampling_mode": kind,
                "replicate": r.get("replicate", r.get("repetition", "")),
                "delta_mae": r["delta_mae"],
                "paired_patient_gene_rows": r.get("paired_patient_gene_rows", ""),
                "patients": r.get("patients", ""),
            })
    destination = out / "Supplementary_Table_S11_bootstrap_and_permutation_draws.tsv.gz"
    write_tsv(destination, ["resampling_mode", "replicate", "delta_mae", "paired_patient_gene_rows", "patients"], rows)
    created.append(destination)

    # S13: patient and gene influence are kept distinct by an explicit unit type.
    _, patient_rows = read_tsv(repo / "results/tables/cp07_patient_influence.tsv")
    _, gene_rows = read_tsv(repo / "results/tables/cp07_gene_influence.tsv.gz")
    influence_patient_ids = {row["patient_id"] for row in patient_rows}
    if influence_patient_ids != set(patient_alias):
        raise SystemExit("Patient-influence IDs do not match the 65 frozen CP07 folds")
    rows = [
        {"unit_type": "PATIENT", "unit_id": patient_alias[r["patient_id"]], "unit_delta_mae": r["patient_delta_mae"], "delta_mae_without_unit": r["delta_mae_without_patient"]}
        for r in patient_rows
    ]
    rows.extend(
        {"unit_type": "GENE", "unit_id": r["gene_entrez_id"], "unit_delta_mae": "", "delta_mae_without_unit": r["delta_mae_without_gene"]}
        for r in gene_rows
    )
    destination = out / "Supplementary_Table_S13_patient_and_gene_influence.tsv.gz"
    write_tsv(destination, ["unit_type", "unit_id", "unit_delta_mae", "delta_mae_without_unit"], rows)
    created.append(destination)

    # S14: all frozen failures/unavailable components, including class limits.
    _, failures = read_tsv(repo / "reports/checkpoints/CP07_gate_c_closeout/gate_failure_ledger.tsv")
    _, robustness = read_tsv(repo / "reports/checkpoints/CP07_gate_c_closeout/mandatory_robustness_registry.tsv")
    _, class_registry = read_tsv(repo / "reports/checkpoints/CP07_gate_c_closeout/variant_class_exploratory_registry.tsv")
    rows = []
    for r in failures:
        rows.append({"record_type": "GATE_FAILURE", "record_id": r["failure_index"], "status": "UNRESOLVED", "reason": r["gate_failure"], "gate_role": r["disposition"], "reopen_gate_c": r["reopen_gate_c"]})
    for r in robustness:
        if r["status"].startswith("UNAVAILABLE"):
            rows.append({"record_type": "UNAVAILABLE_ROBUSTNESS", "record_id": r["analysis_id"], "status": r["status"], "reason": r["note"], "gate_role": r["analysis_family"], "reopen_gate_c": "false"})
    for r in class_registry:
        rows.append({"record_type": "VARIANT_CLASS_SCOPE", "record_id": r.get("analysis_id", r.get("variant_class", "")), "status": r["status"], "reason": r.get("note", ""), "gate_role": "EXPLORATORY_NOT_CONFIRMATORY", "reopen_gate_c": "false"})
    destination = out / "Supplementary_Table_S14_failure_and_unavailable_component_ledger.tsv"
    write_tsv(destination, ["record_type", "record_id", "status", "reason", "gate_role", "reopen_gate_c"], rows)
    created.append(destination)

    # S15: frozen integrity inventories plus explicit claim ceiling.
    inventory_sources = [
        repo / "reports/checkpoints/CP06_reconciliation/sha256sums.txt",
        repo / "reports/checkpoints/CP06_closeout/sha256sums.txt",
        repo / "reports/checkpoints/CP07/sha256sums.txt",
        repo / "reports/checkpoints/CP07_gate_c_closeout/sha256sums.txt",
    ]
    rows = []
    for inv in inventory_sources:
        for line in inv.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            digest, rel = line.split(maxsplit=1)
            rows.append({"record_type": "FROZEN_SHA256", "record_key": rel, "value": digest, "source": str(inv.relative_to(repo))})
    claim_rows = {
        "gate_c_status": "FAIL_GATE_C",
        "interpretation": "BENCHMARK_RESOURCE_ONLY",
        "candidate_lock_authorized": "false",
        "accuracy_or_superiority_claim_allowed": "false",
        "driver_or_pathogenicity_claim_allowed": "false",
        "clinical_utility_claim_allowed": "false",
        "ordinary_permutation_p": "0.053946053946053944",
        "burden_stratified_sensitivity_p": "0.04595404595404595",
        "burden_sensitivity_can_rescue_primary": "false",
        "independent_second_environment_reproduction_performed": "false",
    }
    rows.extend({"record_type": "CLAIM_BOUNDARY", "record_key": k, "value": v, "source": "reports/checkpoints/CP07_gate_c_closeout/claim_boundary.md"} for k, v in claim_rows.items())
    destination = out / "Supplementary_Table_S15_hashes_and_claim_boundary.tsv"
    write_tsv(destination, ["record_type", "record_key", "value", "source"], rows)
    created.append(destination)

    manifest = {
        "schema_version": "boneevo.manuscript.supplementary-tables.v1",
        "operation": "deterministic_formatting_of_frozen_outputs_only",
        "new_endpoint_or_test_introduced": False,
        "original_source_root_for_first_import": "provided_by_user_at_runtime",
        "vendored_frozen_input_root": str(frozen_input_root.relative_to(repo)),
        "external_frozen_inputs": {
            rel: {"sha256": digest, "vendored_path": str((frozen_input_root / rel).relative_to(repo))}
            for rel, digest in EXTERNAL_FROZEN.items()
        },
        "tables": {
            str(p.relative_to(repo)): {"bytes": p.stat().st_size, "sha256": sha256(p)}
            for p in sorted(created)
        },
    }
    manifest_path = out / "supplementary_tables_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    created.append(manifest_path)

    # Submission-facing bundle inventory.  Keep the semantic S1..S15 order
    # rather than lexical S1,S10,S11,... ordering.
    numbered_tables: dict[int, Path] = {}
    for path in created:
        match = re.match(r"Supplementary_Table_S(\d+)_", path.name)
        if match:
            numbered_tables[int(match.group(1))] = path
    if set(numbered_tables) != set(range(1, 16)):
        raise SystemExit("Expected exactly Supplementary Tables S1 through S15")
    bundle_path = repo / "manuscript" / "BoneEvo_supplementary_tables_v3.tsv_bundle_manifest.tsv"
    write_tsv(
        bundle_path,
        ["bundle_id", "path", "bytes", "sha256", "role"],
        [
            {
                "bundle_id": "BoneEvo_supplementary_tables_v3",
                "path": str(numbered_tables[index].relative_to(repo)),
                "bytes": numbered_tables[index].stat().st_size,
                "sha256": sha256(numbered_tables[index]),
                "role": "machine-readable frozen-result supplement",
            }
            for index in range(1, 16)
        ],
    )
    created.append(bundle_path)
    return created


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--frozen-source-root", type=Path, required=True)
    args = parser.parse_args()
    created = build(args.repo.resolve(), args.frozen_source_root.resolve())
    for path in created:
        print(path)


if __name__ == "__main__":
    main()
