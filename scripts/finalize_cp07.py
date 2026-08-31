#!/usr/bin/env python3
"""Validate and lock the final CP07 benchmark/resource release."""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from typing import Iterable, Mapping

import yaml

from boneevo_openonly.cp06 import canonical_json_bytes, sha256_file, write_bytes
from boneevo_openonly.cp07.features import build_fold_features, read_occurrences
from boneevo_openonly.cp07.io import load_molecular_data
from boneevo_openonly.cp07.target import fit_apply_targets


class CP07FinalizationError(RuntimeError):
    """Fail-closed CP07 release validation error."""


CORE_ARTIFACTS = (
    "config/cp07.yaml",
    "data/manifests/cp07_input_manifest.lock.json",
    "data/manifests/cp07_result_manifest.lock.json",
    "data/interim/cp07_incremental_value_v1/prepared/variant_occurrences.tsv.gz",
    "reports/checkpoints/CP07_start/start_gate.json",
    "reports/checkpoints/CP07_start/target_gate.json",
    "reports/checkpoints/CP07/evaluation_calibration_lock.md",
    "reports/checkpoints/CP07/primary_prediction_manifest.json",
    "reports/checkpoints/CP07/point_bootstrap_manifest.json",
    "reports/checkpoints/CP07/permutation_manifest.json",
    "reports/checkpoints/CP07/permutation_manifest_burden_stratified.json",
    "reports/checkpoints/CP07/permutation_supervisor_launch.json",
    "reports/checkpoints/CP07/permutation_supervisor_status.json",
    "reports/checkpoints/CP07/robustness_manifest.json",
    "reports/checkpoints/CP07/CP07_gate_c_report.md",
    "results/tables/cp07_outer_predictions.tsv.gz",
    "results/tables/cp07_outer_fold_audit.tsv",
    "results/tables/cp07_primary_metrics.tsv",
    "results/tables/cp07_patient_bootstrap.tsv.gz",
    "results/tables/cp07_patient_influence.tsv",
    "results/tables/cp07_gene_influence.tsv.gz",
    "results/tables/cp07_patient_permutations.tsv.gz",
    "results/tables/cp07_patient_permutations_burden_stratified.tsv.gz",
    "results/tables/cp07_robustness.tsv",
)


def acceptance_decision(gate_c_status: str) -> str:
    if gate_c_status == "PASS_GATE_C":
        return "PASS_GATE_C"
    if gate_c_status == "FAIL_GATE_C":
        return "FAIL_GATE_C_BENCHMARK_RESOURCE"
    raise CP07FinalizationError("gate_c_status_invalid")


def verify_sha256_inventory(root: Path, inventory: Path) -> None:
    for line in inventory.read_text("ascii").splitlines():
        match = re.fullmatch(r"([0-9a-f]{64})  (.+)", line)
        if match is None:
            raise CP07FinalizationError("sha256_inventory_line_invalid")
        path = root / match.group(2)
        if not path.is_file() or sha256_file(path) != match.group(1):
            raise CP07FinalizationError(f"sha256_inventory_mismatch:{match.group(2)}")


def _read_json(path: Path) -> dict[str, object]:
    value = json.loads(path.read_text("utf-8"))
    if not isinstance(value, dict):
        raise CP07FinalizationError(f"json_object_required:{path}")
    return value


def _read_tsv(path: Path, *, compressed: bool = False) -> list[dict[str, str]]:
    if compressed:
        handle = gzip.open(path, "rt", encoding="utf-8", errors="strict", newline="")
    else:
        handle = path.open("r", encoding="utf-8", errors="strict", newline="")
    with handle:
        return list(csv.DictReader(handle, delimiter="\t", strict=True))


def _artifact(path: Path, root: Path) -> dict[str, object]:
    return {
        "path": path.relative_to(root).as_posix(),
        "bytes": path.stat().st_size,
        "sha256": sha256_file(path),
    }


def _git_head(root: Path) -> str:
    return subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=root,
        check=True,
        text=True,
        capture_output=True,
    ).stdout.strip()


def _expanded_artifacts(root: Path) -> tuple[str, ...]:
    paths = set(CORE_ARTIFACTS)
    paths.update(
        path.relative_to(root).as_posix()
        for pattern in (
            "src/boneevo_openonly/cp07/*.py",
            "scripts/*cp07*.py",
            "tests/unit/test_cp07_*.py",
        )
        for path in root.glob(pattern)
    )
    paths.add("scripts/finalize_cp07.py")
    paths.add("tests/unit/test_finalize_cp07.py")
    return tuple(sorted(paths))


def _verify_result_lock(root: Path) -> int:
    manifest = _read_json(root / "data/manifests/cp07_result_manifest.lock.json")
    if (
        manifest.get("schema_version") != 1
        or manifest.get("seed") != 20260820
        or manifest.get("provenance")
        != "BoneEvo CP07 molecular incremental-value release"
    ):
        raise CP07FinalizationError("result_manifest_metadata_invalid")
    files = manifest.get("files")
    if not isinstance(files, dict) or len(files) != 12:
        raise CP07FinalizationError("result_manifest_file_count_invalid")
    for relative, record in files.items():
        if not isinstance(relative, str) or not isinstance(record, dict):
            raise CP07FinalizationError("result_manifest_entry_invalid")
        path = root / relative
        if not path.is_file() or sha256_file(path) != record.get("sha256"):
            raise CP07FinalizationError(f"result_manifest_drift:{relative}")
    return len(files)


def _outer_unavailability(root: Path, config: Mapping[str, object]) -> dict[str, object]:
    sources = config["source_files"]
    if not isinstance(sources, dict):
        raise CP07FinalizationError("cp07_sources_invalid")
    occurrences = read_occurrences(
        root / "data/interim/cp07_incremental_value_v1/prepared/variant_occurrences.tsv.gz"
    )
    molecular = load_molecular_data(
        root / str(sources["rna_tpm"]),
        root / str(sources["gene_level_cna"]),
        root / str(sources["clinical_sample"]),
    )
    patients = tuple(
        sorted(
            {row.patient_id for row in occurrences}
            & molecular.rna_patients
            & molecular.cna_patients
        )
    )
    feature_reasons: Counter[str] = Counter()
    target_reasons: Counter[str] = Counter()
    available = 0
    target_config = config["target"]
    if not isinstance(target_config, dict):
        raise CP07FinalizationError("cp07_target_config_invalid")
    for held_out in patients:
        training = tuple(patient for patient in patients if patient != held_out)
        features = build_fold_features(
            occurrences,
            training,
            (held_out,),
            molecular,
        )
        feature_reasons.update(features.unavailable_reasons.values())
        targets = fit_apply_targets(
            molecular,
            training,
            tuple(features.records),
            min_training_n=int(target_config["min_complete_training_patients"]),
        )
        for record in targets.values():
            if record.status == "TARGET_AVAILABLE":
                available += 1
            else:
                target_reasons[record.reason] += 1
    return {
        "outer_eval_feature_unavailable_reasons": dict(sorted(feature_reasons.items())),
        "outer_eval_target_unavailable_reasons": dict(sorted(target_reasons.items())),
        "outer_eval_target_available": available,
    }


def _robustness_summary(rows: Iterable[Mapping[str, str]]) -> dict[str, object]:
    fields = (
        "status",
        "analysis_patients",
        "paired_patient_gene_rows",
        "delta_mae",
        "bootstrap_ci_lower",
        "bootstrap_ci_upper",
        "direction_stable",
        "empirical_p",
        "gate_threshold_pass",
        "note",
    )
    result: dict[str, object] = {}
    for row in rows:
        analysis_id = row.get("analysis_id", "")
        if not analysis_id or analysis_id in result:
            raise CP07FinalizationError("robustness_analysis_id_invalid")
        result[analysis_id] = {
            field: row[field] for field in fields if row.get(field, "")
        }
    return result


def finalize(
    root: Path,
    test_summary: str,
    *,
    source_commit: str | None = None,
) -> dict[str, object]:
    root = root.resolve()
    if re.fullmatch(r"[1-9][0-9]* passed", test_summary) is None:
        raise CP07FinalizationError("test_summary_invalid")
    artifacts = _expanded_artifacts(root)
    missing = [relative for relative in artifacts if not (root / relative).is_file()]
    if missing:
        raise CP07FinalizationError("required_artifacts_missing:" + ",".join(missing))
    result_lock_files = _verify_result_lock(root)
    config = yaml.safe_load((root / "config/cp07.yaml").read_text("utf-8"))
    if not isinstance(config, dict) or int(config.get("analysis_seed", -1)) != 20260820:
        raise CP07FinalizationError("cp07_config_invalid")

    predictions = _read_tsv(
        root / "results/tables/cp07_outer_predictions.tsv.gz", compressed=True
    )
    bootstrap = _read_tsv(
        root / "results/tables/cp07_patient_bootstrap.tsv.gz", compressed=True
    )
    ordinary = _read_tsv(
        root / "results/tables/cp07_patient_permutations.tsv.gz", compressed=True
    )
    burden = _read_tsv(
        root / "results/tables/cp07_patient_permutations_burden_stratified.tsv.gz",
        compressed=True,
    )
    robustness_rows = _read_tsv(root / "results/tables/cp07_robustness.tsv")
    metrics = _read_tsv(root / "results/tables/cp07_primary_metrics.tsv")
    if (
        len(predictions) != 2173
        or len({row["patient_id"] for row in predictions}) != 65
        or len({row["gene_entrez_id"] for row in predictions}) != 1949
        or len(bootstrap) != 2000
        or len(ordinary) != 1000
        or len(burden) != 1000
        or len(robustness_rows) != 24
        or len(metrics) != 1
    ):
        raise CP07FinalizationError("cp07_result_count_invalid")
    if {int(row["patients"]) for row in ordinary + burden} != {65}:
        raise CP07FinalizationError("permutation_patient_coverage_invalid")

    robustness_manifest = _read_json(
        root / "reports/checkpoints/CP07/robustness_manifest.json"
    )
    gate_status = str(robustness_manifest.get("gate_c_status"))
    decision = acceptance_decision(gate_status)
    failures = robustness_manifest.get("gate_c_failures")
    if (
        robustness_manifest.get("status") != "CP07_ROBUSTNESS_COMPLETE"
        or not isinstance(failures, list)
        or "ORDINARY_PERMUTATION_P_GT_0_05" not in failures
        or "MANDATORY_ROBUSTNESS_DIRECTION_NOT_STABLE" not in failures
        or metrics[0].get("gate_c_status") != gate_status
    ):
        raise CP07FinalizationError("gate_c_artifacts_inconsistent")
    claim_guards = robustness_manifest.get("claim_guards")
    if not isinstance(claim_guards, dict) or any(claim_guards.values()):
        raise CP07FinalizationError("claim_guards_invalid")

    point = robustness_manifest["primary"]
    if not isinstance(point, dict):
        raise CP07FinalizationError("primary_result_invalid")
    unavailability = _outer_unavailability(root, config)
    if unavailability["outer_eval_target_available"] != 2173:
        raise CP07FinalizationError("outer_target_available_count_invalid")
    occurrence_rows = read_occurrences(
        root / "data/interim/cp07_incremental_value_v1/prepared/variant_occurrences.tsv.gz"
    )
    artifact_records = {
        relative: _artifact(root / relative, root) for relative in artifacts
    }
    manifest: dict[str, object] = {
        "schema_version": "boneevo.cp07.final-acceptance.v1",
        "status": "CP07_COMPLETE",
        "decision": decision,
        "gate_c_status": gate_status,
        "analysis_seed": 20260820,
        "source_commit": source_commit or _git_head(root),
        "tests": test_summary,
        "result_manifest_strictly_verified": True,
        "result_manifest_file_count": result_lock_files,
        "counts": {
            "primary_eligible_occurrences": len(occurrence_rows),
            "primary_occurrence_patients": len({row.patient_id for row in occurrence_rows}),
            "primary_occurrence_genes": len({row.gene_entrez_id for row in occurrence_rows}),
            "analysis_patients": 65,
            "paired_patient_gene_predictions": len(predictions),
            "prediction_genes": len({row["gene_entrez_id"] for row in predictions}),
            "bootstrap_repetitions": len(bootstrap),
            "ordinary_permutation_repetitions": len(ordinary),
            "burden_stratified_permutation_repetitions": len(burden),
            "robustness_registry_rows": len(robustness_rows),
        },
        "unavailable_target_and_feature_reasons": unavailability,
        "primary": point,
        "gate_c_failures": failures,
        "unavailable_frozen_components": robustness_manifest.get(
            "unavailable_frozen_components"
        ),
        "robustness_results": _robustness_summary(robustness_rows),
        "claim_guards": claim_guards,
        "interpretation": "BENCHMARK_RESOURCE_ONLY",
        "candidate_lock_authorized": False,
        "independent_second_environment_reproduction_performed": False,
        "sha_inventory_path": "reports/checkpoints/CP07/sha256sums.txt",
        "artifacts": artifact_records,
    }
    report_root = root / "reports/checkpoints/CP07"
    manifest_path = report_root / "final_acceptance_manifest.json"
    inventory_path = report_root / "sha256sums.txt"
    write_bytes(manifest_path, canonical_json_bytes(manifest))
    inventory_paths = sorted({root / relative for relative in artifacts} | {manifest_path})
    inventory = "".join(
        f"{sha256_file(path)}  {path.relative_to(root).as_posix()}\n"
        for path in inventory_paths
    )
    write_bytes(inventory_path, inventory.encode("ascii"))
    verify_sha256_inventory(root, inventory_path)
    print(
        json.dumps(
            {
                "status": "CP07_FINAL_ACCEPTANCE_WRITTEN",
                "decision": decision,
                "artifacts": len(artifact_records),
                "manifest": manifest_path.relative_to(root).as_posix(),
                "sha_inventory": inventory_path.relative_to(root).as_posix(),
            },
            sort_keys=True,
        )
    )
    return manifest


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--tests", required=True, help="Exact pytest summary, e.g. '378 passed'")
    parser.add_argument("--source-commit", default=None)
    args = parser.parse_args()
    try:
        finalize(
            args.root,
            args.tests,
            source_commit=args.source_commit,
        )
    except (CP07FinalizationError, OSError, KeyError, TypeError, ValueError) as exc:
        print(json.dumps({"status": "FAIL_CP07_FINALIZATION", "reason": str(exc)}, sort_keys=True))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
