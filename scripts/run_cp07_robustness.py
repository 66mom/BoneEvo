#!/usr/bin/env python3
"""Run applicable frozen CP07 robustness analyses and finalize Gate C."""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from dataclasses import dataclass
import gzip
import json
import math
from pathlib import Path
import sys
from typing import Mapping, Sequence

import numpy as np
import yaml

from boneevo_openonly.cp06 import canonical_json_bytes, sha256_file, tsv_bytes, write_bytes
from boneevo_openonly.cp07.evaluate import (
    PredictionRow,
    bootstrap_patient_delta_mae,
    gene_influence,
    patient_influence,
    patient_weighted_delta_mae,
    patient_weighted_mae_pair,
    percentile_interval,
    read_predictions,
)
from boneevo_openonly.cp07.features import Occurrence, coherent_class, read_occurrences
from boneevo_openonly.cp07.io import MolecularData, load_molecular_data
from boneevo_openonly.cp07.pipeline import CP07PipelineError, OuterPrediction, run_outer_fold
from boneevo_openonly.cp07.robustness import (
    exclude_gene_symbols,
    exclude_multi_sample_patients,
    gate_c_failures,
    select_index_sample_occurrences,
)


ROBUSTNESS_HEADER = (
    "analysis_id",
    "analysis_family",
    "status",
    "required_for_gate_c",
    "analysis_patients",
    "occurrence_rows",
    "paired_patient_gene_rows",
    "delta_mae",
    "bootstrap_ci_lower",
    "bootstrap_ci_upper",
    "direction_positive",
    "direction_stable",
    "empirical_p",
    "gate_threshold_pass",
    "note",
)


METRICS_HEADER = (
    "analysis",
    "analysis_patients",
    "paired_patient_gene_rows",
    "baseline_mae",
    "extended_mae",
    "delta_mae",
    "bootstrap_repetitions",
    "bootstrap_ci_lower",
    "bootstrap_ci_upper",
    "bootstrap_lower_gt_zero",
    "ordinary_permutation_p",
    "ordinary_permutation_gate_pass",
    "burden_stratified_permutation_p",
    "burden_stratified_permutation_gate_pass",
    "mandatory_robustness_total",
    "mandatory_robustness_passed",
    "mandatory_robustness_unavailable",
    "gate_c_status",
)


@dataclass(frozen=True)
class ModeResult:
    analysis_id: str
    analysis_patients: int
    occurrence_rows: int
    paired_rows: int
    baseline_mae: float
    extended_mae: float
    delta_mae: float
    bootstrap_ci_lower: float
    bootstrap_ci_upper: float

    @property
    def direction_positive(self) -> bool:
        return self.delta_mae > 0.0


def _mapping(value: object, code: str) -> Mapping[str, object]:
    if not isinstance(value, dict):
        raise ValueError(code)
    return value


def _relative(root: Path, value: object) -> Path:
    if not isinstance(value, str) or not value:
        raise ValueError("cp07_path_invalid")
    path = (root / value).resolve()
    path.relative_to(root)
    return path


def _read_json(path: Path) -> dict[str, object]:
    value = json.loads(path.read_text("utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"json_object_required:{path}")
    return value


def _prediction_rows(rows: Sequence[OuterPrediction]) -> tuple[PredictionRow, ...]:
    return tuple(
        PredictionRow(
            patient_id=row.patient_id,
            gene_entrez_id=row.gene_entrez_id,
            target=row.target,
            prediction_baseline=row.prediction_baseline,
            prediction_extended=row.prediction_extended,
        )
        for row in rows
    )


def _run_mode(
    analysis_id: str,
    occurrences: Sequence[Occurrence],
    molecular: MolecularData,
    *,
    penalties: Sequence[float],
    seed: int,
    inner_folds: int,
    min_training_n: int,
    bootstrap_repetitions: int,
    evo2_score: str = "combined",
    evo2_aggregation: str = "maximum",
) -> ModeResult:
    analysis_patients = tuple(
        sorted(
            {row.patient_id for row in occurrences}
            & molecular.rna_patients
            & molecular.cna_patients
        )
    )
    if len(analysis_patients) < max(inner_folds + 1, min_training_n + 1):
        raise ValueError("analysis_patients_below_frozen_minimum")
    predictions: list[OuterPrediction] = []
    for held_out in analysis_patients:
        fold_predictions, audit = run_outer_fold(
            occurrences,
            molecular,
            analysis_patients,
            held_out_patient=held_out,
            penalties=penalties,
            seed=seed,
            inner_folds=inner_folds,
            min_training_n=min_training_n,
            evo2_score=evo2_score,
            evo2_aggregation=evo2_aggregation,
        )
        if audit.patient_overlap_count:
            raise CP07PipelineError("robustness_outer_patient_overlap")
        predictions.extend(fold_predictions)
    paired = _prediction_rows(predictions)
    if {row.patient_id for row in paired} != set(analysis_patients):
        raise CP07PipelineError("robustness_patient_prediction_coverage_failure")
    baseline_mae, extended_mae = patient_weighted_mae_pair(paired)
    delta = patient_weighted_delta_mae(paired)
    bootstrap = bootstrap_patient_delta_mae(
        paired,
        repetitions=bootstrap_repetitions,
        seed=seed,
    )
    ci_lower, ci_upper = percentile_interval(bootstrap)
    return ModeResult(
        analysis_id=analysis_id,
        analysis_patients=len(analysis_patients),
        occurrence_rows=len(occurrences),
        paired_rows=len(paired),
        baseline_mae=baseline_mae,
        extended_mae=extended_mae,
        delta_mae=delta,
        bootstrap_ci_lower=ci_lower,
        bootstrap_ci_upper=ci_upper,
    )


def _complete_row(
    result: ModeResult,
    *,
    family: str,
    required: bool,
    note: str = "",
) -> dict[str, object]:
    return {
        "analysis_id": result.analysis_id,
        "analysis_family": family,
        "status": "COMPLETE",
        "required_for_gate_c": str(required).lower(),
        "analysis_patients": result.analysis_patients,
        "occurrence_rows": result.occurrence_rows,
        "paired_patient_gene_rows": result.paired_rows,
        "delta_mae": result.delta_mae,
        "bootstrap_ci_lower": result.bootstrap_ci_lower,
        "bootstrap_ci_upper": result.bootstrap_ci_upper,
        "direction_positive": str(result.direction_positive).lower(),
        "direction_stable": str(result.direction_positive).lower(),
        "empirical_p": "",
        "gate_threshold_pass": "",
        "note": note,
    }


def _unavailable_row(
    analysis_id: str,
    *,
    family: str,
    required: bool,
    note: str,
) -> dict[str, object]:
    return {
        "analysis_id": analysis_id,
        "analysis_family": family,
        "status": "UNAVAILABLE_FROZEN_DEFINITION_OR_DATA",
        "required_for_gate_c": str(required).lower(),
        "analysis_patients": "",
        "occurrence_rows": "",
        "paired_patient_gene_rows": "",
        "delta_mae": "",
        "bootstrap_ci_lower": "",
        "bootstrap_ci_upper": "",
        "direction_positive": "",
        "direction_stable": "false" if required else "",
        "empirical_p": "",
        "gate_threshold_pass": "false" if required else "",
        "note": note,
    }


def _official_index_samples(path: Path) -> dict[str, str]:
    samples: dict[str, list[str]] = defaultdict(list)
    with path.open("r", encoding="utf-8", errors="strict", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", strict=True):
            if (
                row.get("mapping_status") != "PASS"
                or row.get("index_sample_rule")
                != "LEXICOGRAPHICALLY_FIRST_FULL_OFFICIAL_SAMPLE_ID"
            ):
                raise ValueError("official_index_sample_mapping_invalid")
            samples[row["patient_id"]].append(row["mutation_sample_id"])
    if not samples:
        raise ValueError("official_index_sample_mapping_empty")
    return {patient: min(values) for patient, values in samples.items()}


def _format(value: object) -> str:
    if value == "":
        return "—"
    if isinstance(value, float):
        return f"{value:.8g}"
    return str(value)


def _report(
    rows: Sequence[Mapping[str, object]],
    *,
    gate_status: str,
    failures: Sequence[str],
    primary: ModeResult,
    ordinary_p: float,
    burden_p: float,
) -> bytes:
    lines = [
        "# CP07 Gate C report",
        "",
        f"Final status: **{gate_status}**",
        "",
        "CP07 tested whether frozen Evo2 scores add patient-level out-of-sample molecular explanatory value beyond the frozen conventional baseline. The observed direction and patient-bootstrap interval were positive, but the ordinary frozen patient-label permutation did not meet the prespecified `p <= 0.05` criterion. Gate C therefore does not pass.",
        "",
        "## Primary result",
        "",
        f"- patient-weighted delta MAE: `{primary.delta_mae:.17g}`",
        f"- 95% patient-bootstrap interval: `[{primary.bootstrap_ci_lower:.17g}, {primary.bootstrap_ci_upper:.17g}]`",
        f"- ordinary add-one one-sided permutation p: `{ordinary_p:.17g}` — {'PASS' if ordinary_p <= 0.05 else 'FAIL'}",
        f"- burden-stratified add-one one-sided permutation p: `{burden_p:.17g}` — {'PASS' if burden_p <= 0.05 else 'FAIL'}",
        "",
        "## Gate failures",
        "",
    ]
    lines.extend(f"- `{failure}`" for failure in failures)
    lines.extend(
        [
            "",
            "## Robustness registry",
            "",
            "| Analysis | Family | Status | Patients | Delta MAE | Direction stable | Note |",
            "|---|---|---:|---:|---:|---:|---|",
        ]
    )
    for row in rows:
        note = str(row.get("note", "")).replace("|", "/")
        lines.append(
            "| "
            + " | ".join(
                (
                    str(row.get("analysis_id", "")),
                    str(row.get("analysis_family", "")),
                    str(row.get("status", "")),
                    _format(row.get("analysis_patients", "")),
                    _format(row.get("delta_mae", "")),
                    _format(row.get("direction_stable", "")),
                    note,
                )
            )
            + " |"
        )
    lines.extend(
        [
            "",
            "## Interpretation boundary",
            "",
            "This is a benchmark/resource result. It does not establish clinical prediction, pathogenicity, causal mechanism, treatment selection, or survival value. Gate C remains failed even when individual sensitivity analyses retain a positive direction; no candidate lock or new-biology claim is authorized from CP07.",
            "",
            "The ultra-large-gene exclusion and gene-length/mutation-opportunity adjustment were prospectively required, but the repository contains neither a frozen hashed ultra-large-gene list nor a frozen versioned gene-length/opportunity annotation. Because outcomes had already been viewed, these definitions were not added post hoc and are reported as unavailable.",
            "",
        ]
    )
    return "\n".join(lines).encode("utf-8")


def run(root: Path, config_path: Path) -> dict[str, object]:
    root = root.resolve()
    config = yaml.safe_load(config_path.resolve().read_text("utf-8"))
    config_map = _mapping(config, "cp07_config_invalid")
    if config_map.get("schema_version") != "boneevo.cp07.incremental-value-config.v1":
        raise ValueError("cp07_config_invalid")
    sources = _mapping(config_map.get("source_files"), "cp07_sources_invalid")
    model = _mapping(config_map.get("model"), "cp07_model_invalid")
    target = _mapping(config_map.get("target"), "cp07_target_invalid")
    seed = int(config_map["analysis_seed"])
    penalties = tuple(float(value) for value in model["penalties"])  # type: ignore[index]
    inner_folds = int(model["inner_folds"])
    min_training_n = int(target["min_complete_training_patients"])
    bootstrap_repetitions = int(model["bootstrap_repetitions"])

    prediction_path = root / "results/tables/cp07_outer_predictions.tsv.gz"
    prediction_manifest = _read_json(
        root / "reports/checkpoints/CP07/primary_prediction_manifest.json"
    )
    if (
        prediction_manifest.get("status") != "CP07_PRIMARY_PREDICTIONS_COMPLETE"
        or _mapping(prediction_manifest.get("outputs"), "prediction_outputs_invalid").get(
            "outer_predictions_sha256"
        )
        != sha256_file(prediction_path)
    ):
        raise ValueError("primary_prediction_manifest_invalid")

    point_manifest_path = root / "reports/checkpoints/CP07/point_bootstrap_manifest.json"
    point_manifest = _read_json(point_manifest_path)
    point_outputs = _mapping(point_manifest.get("outputs"), "point_outputs_invalid")
    for label in ("primary_metrics", "patient_bootstrap", "patient_influence", "gene_influence"):
        path = _relative(root, point_outputs[label])
        if sha256_file(path) != point_outputs[f"{label}_sha256"]:
            raise ValueError(f"point_output_sha_mismatch:{label}")

    permutation_manifests = {}
    for mode, suffix in (("ordinary", ""), ("burden_stratified", "_burden_stratified")):
        manifest = _read_json(
            root / f"reports/checkpoints/CP07/permutation_manifest{suffix}.json"
        )
        output = _relative(root, manifest.get("output"))
        if (
            manifest.get("status") != "CP07_PERMUTATIONS_COMPLETE"
            or manifest.get("mode") != mode
            or int(manifest.get("repetitions", -1)) != 1000
            or sha256_file(output) != manifest.get("output_sha256")
        ):
            raise ValueError(f"permutation_manifest_invalid:{mode}")
        permutation_manifests[mode] = manifest

    occurrences = read_occurrences(
        root / "data/interim/cp07_incremental_value_v1/prepared/variant_occurrences.tsv.gz"
    )
    molecular = load_molecular_data(
        _relative(root, sources["rna_tpm"]),
        _relative(root, sources["gene_level_cna"]),
        _relative(root, sources["clinical_sample"]),
    )
    primary_rows = read_predictions(prediction_path)
    primary_baseline, primary_extended = patient_weighted_mae_pair(primary_rows)
    primary_bootstrap = _relative(root, point_outputs["patient_bootstrap"])
    with gzip.open(primary_bootstrap, "rt", encoding="utf-8", errors="strict", newline="") as handle:
        bootstrap_values = tuple(
            float(row["delta_mae"])
            for row in csv.DictReader(handle, delimiter="\t", strict=True)
        )
    primary_ci = percentile_interval(bootstrap_values)
    primary = ModeResult(
        analysis_id="primary",
        analysis_patients=len({row.patient_id for row in primary_rows}),
        occurrence_rows=len(occurrences),
        paired_rows=len(primary_rows),
        baseline_mae=primary_baseline,
        extended_mae=primary_extended,
        delta_mae=patient_weighted_delta_mae(primary_rows),
        bootstrap_ci_lower=primary_ci[0],
        bootstrap_ci_upper=primary_ci[1],
    )

    rows: list[dict[str, object]] = [
        _complete_row(primary, family="primary", required=True, note="Frozen primary analysis")
    ]
    index_samples = _official_index_samples(
        _relative(root, sources["patient_sample_mapping"])
    )
    modes = (
        (
            "remove_multi_sample_patients",
            exclude_multi_sample_patients(occurrences),
            "combined",
            "maximum",
        ),
        (
            "deterministic_index_sample",
            select_index_sample_occurrences(occurrences, index_samples),
            "combined",
            "maximum",
        ),
        (
            "remove_tp53_rb1",
            exclude_gene_symbols(occurrences, {"TP53", "RB1"}),
            "combined",
            "maximum",
        ),
        (
            "strand_concordant_only",
            tuple(row for row in occurrences if not row.sign_discordant),
            "combined",
            "maximum",
        ),
        ("forward_only_evo2", occurrences, "forward", "maximum"),
        ("reverse_complement_only_evo2", occurrences, "reverse_complement", "maximum"),
        ("mean_evo2_percentile", occurrences, "combined", "mean"),
        (
            "top_two_evo2_percentile_sum_zero_padded",
            occurrences,
            "combined",
            "top_two_sum_zero_padded",
        ),
    )
    mode_results: dict[str, ModeResult] = {}
    for analysis_id, mode_occurrences, score_mode, aggregation_mode in modes:
        print(f"CP07 robustness: {analysis_id}", flush=True)
        try:
            result = _run_mode(
                analysis_id,
                mode_occurrences,
                molecular,
                penalties=penalties,
                seed=seed,
                inner_folds=inner_folds,
                min_training_n=min_training_n,
                bootstrap_repetitions=bootstrap_repetitions,
                evo2_score=score_mode,
                evo2_aggregation=aggregation_mode,
            )
        except (CP07PipelineError, ValueError, np.linalg.LinAlgError) as exc:
            rows.append(
                _unavailable_row(
                    analysis_id,
                    family="mandatory_sensitivity",
                    required=True,
                    note=f"Frozen pipeline could not evaluate this mode: {exc}",
                )
            )
            continue
        mode_results[analysis_id] = result
        rows.append(
            _complete_row(result, family="mandatory_sensitivity", required=True)
        )

    rows.extend(
        (
            _unavailable_row(
                "remove_ultra_large_genes",
                family="mandatory_sensitivity",
                required=True,
                note="No frozen hashed ultra-large-gene list exists in the repository; post-outcome definition prohibited.",
            ),
            _unavailable_row(
                "gene_length_mutation_opportunity_control",
                family="mandatory_sensitivity",
                required=True,
                note="No frozen versioned/hash-locked gene-length or mutation-opportunity annotation exists; post-outcome acquisition prohibited.",
            ),
        )
    )

    patient_loo = patient_influence(primary_rows)
    patient_min = min(patient_loo.values())
    rows.append(
        {
            "analysis_id": "leave_one_patient_out_influence",
            "analysis_family": "influence",
            "status": "COMPLETE",
            "required_for_gate_c": "true",
            "analysis_patients": len(patient_loo),
            "occurrence_rows": "",
            "paired_patient_gene_rows": len(primary_rows),
            "delta_mae": patient_min,
            "bootstrap_ci_lower": "",
            "bootstrap_ci_upper": "",
            "direction_positive": str(patient_min > 0.0).lower(),
            "direction_stable": str(patient_min > 0.0).lower(),
            "empirical_p": "",
            "gate_threshold_pass": "",
            "note": "delta_mae is the minimum across all leave-one-patient-out summaries",
        }
    )
    gene_loo = gene_influence(primary_rows)
    gene_min = min(gene_loo.values())
    rows.append(
        {
            "analysis_id": "leave_one_gene_out_influence",
            "analysis_family": "influence",
            "status": "COMPLETE",
            "required_for_gate_c": "true",
            "analysis_patients": primary.analysis_patients,
            "occurrence_rows": "",
            "paired_patient_gene_rows": len(gene_loo),
            "delta_mae": gene_min,
            "bootstrap_ci_lower": "",
            "bootstrap_ci_upper": "",
            "direction_positive": str(gene_min > 0.0).lower(),
            "direction_stable": str(gene_min > 0.0).lower(),
            "empirical_p": "",
            "gate_threshold_pass": "",
            "note": "delta_mae is the minimum across all leave-one-gene-out summaries; stricter than highlighted genes only",
        }
    )

    class_results: dict[str, ModeResult] = {}
    classes = sorted({coherent_class(row) for row in occurrences})
    for class_name in classes:
        analysis_id = f"variant_class_{class_name.lower()}"
        print(f"CP07 robustness: {analysis_id}", flush=True)
        class_occurrences = tuple(
            row for row in occurrences if coherent_class(row) == class_name
        )
        try:
            result = _run_mode(
                analysis_id,
                class_occurrences,
                molecular,
                penalties=penalties,
                seed=seed,
                inner_folds=inner_folds,
                min_training_n=min_training_n,
                bootstrap_repetitions=bootstrap_repetitions,
            )
        except (CP07PipelineError, ValueError, np.linalg.LinAlgError) as exc:
            rows.append(
                _unavailable_row(
                    analysis_id,
                    family="variant_class_direction",
                    required=False,
                    note=f"Class direction unavailable under the frozen pipeline: {exc}",
                )
            )
            continue
        class_results[class_name] = result
        rows.append(
            _complete_row(
                result,
                family="variant_class_direction",
                required=False,
                note="Directional class sensitivity only; no frozen class-specific permutation/FDR rule permits confirmatory class inference.",
            )
        )
    rows.append(
        _unavailable_row(
            "prespecified_variant_class_stable_effect",
            family="gate_c_component",
            required=True,
            note="Class directions were computed where possible, but no pre-outcome class-specific permutation/FDR calibration was frozen; confirmatory class-effect criterion is not evaluable.",
        )
    )

    ordinary_p = float(permutation_manifests["ordinary"]["add_one_one_sided_empirical_p"])
    burden_p = float(
        permutation_manifests["burden_stratified"]["add_one_one_sided_empirical_p"]
    )
    for mode, value in (("ordinary", ordinary_p), ("burden_stratified", burden_p)):
        passed = value <= 0.05
        rows.append(
            {
                "analysis_id": f"{mode}_patient_label_permutation",
                "analysis_family": "permutation",
                "status": "COMPLETE",
                "required_for_gate_c": "true",
                "analysis_patients": primary.analysis_patients,
                "occurrence_rows": len(occurrences),
                "paired_patient_gene_rows": 1000,
                "delta_mae": primary.delta_mae,
                "bootstrap_ci_lower": "",
                "bootstrap_ci_upper": "",
                "direction_positive": str(primary.direction_positive).lower(),
                "direction_stable": str(passed).lower(),
                "empirical_p": value,
                "gate_threshold_pass": str(passed).lower(),
                "note": "Frozen add-one one-sided empirical p-value",
            }
        )

    required_direction = [
        result.direction_positive for result in mode_results.values()
    ] + [patient_min > 0.0, gene_min > 0.0]
    unavailable_required = [
        "remove_ultra_large_genes",
        "gene_length_mutation_opportunity_control",
    ]
    failures = gate_c_failures(
        delta_mae=primary.delta_mae,
        bootstrap_lower=primary.bootstrap_ci_lower,
        ordinary_permutation_p=ordinary_p,
        burden_permutation_p=burden_p,
        required_robustness=required_direction,
        unavailable_required=unavailable_required,
        stable_variant_class=False,
    )
    gate_status = "PASS_GATE_C" if not failures else "FAIL_GATE_C"

    robustness_path = root / "results/tables/cp07_robustness.tsv"
    metrics_path = root / "results/tables/cp07_primary_metrics.tsv"
    report_path = root / "reports/checkpoints/CP07/CP07_gate_c_report.md"
    write_bytes(robustness_path, tsv_bytes(rows, ROBUSTNESS_HEADER))
    required_rows = [row for row in rows if row["required_for_gate_c"] == "true"]
    passed_rows = [row for row in required_rows if row.get("direction_stable") == "true"]
    unavailable_rows = [row for row in required_rows if str(row["status"]).startswith("UNAVAILABLE")]
    write_bytes(
        metrics_path,
        tsv_bytes(
            [
                {
                    "analysis": "primary_patient_weighted_delta_mae",
                    "analysis_patients": primary.analysis_patients,
                    "paired_patient_gene_rows": primary.paired_rows,
                    "baseline_mae": primary.baseline_mae,
                    "extended_mae": primary.extended_mae,
                    "delta_mae": primary.delta_mae,
                    "bootstrap_repetitions": bootstrap_repetitions,
                    "bootstrap_ci_lower": primary.bootstrap_ci_lower,
                    "bootstrap_ci_upper": primary.bootstrap_ci_upper,
                    "bootstrap_lower_gt_zero": str(primary.bootstrap_ci_lower > 0.0).lower(),
                    "ordinary_permutation_p": ordinary_p,
                    "ordinary_permutation_gate_pass": str(ordinary_p <= 0.05).lower(),
                    "burden_stratified_permutation_p": burden_p,
                    "burden_stratified_permutation_gate_pass": str(burden_p <= 0.05).lower(),
                    "mandatory_robustness_total": len(required_rows),
                    "mandatory_robustness_passed": len(passed_rows),
                    "mandatory_robustness_unavailable": len(unavailable_rows),
                    "gate_c_status": gate_status,
                }
            ],
            METRICS_HEADER,
        ),
    )
    write_bytes(
        report_path,
        _report(
            rows,
            gate_status=gate_status,
            failures=failures,
            primary=primary,
            ordinary_p=ordinary_p,
            burden_p=burden_p,
        ),
    )

    point_manifest["gate_c_status"] = gate_status
    point_manifest["outputs"]["primary_metrics_sha256"] = sha256_file(metrics_path)  # type: ignore[index]
    write_bytes(point_manifest_path, canonical_json_bytes(point_manifest))

    result: dict[str, object] = {
        "schema_version": "boneevo.cp07.robustness-manifest.v1",
        "status": "CP07_ROBUSTNESS_COMPLETE",
        "gate_c_status": gate_status,
        "analysis_seed": seed,
        "primary": {
            "delta_mae": primary.delta_mae,
            "bootstrap_ci_lower": primary.bootstrap_ci_lower,
            "bootstrap_ci_upper": primary.bootstrap_ci_upper,
            "ordinary_permutation_p": ordinary_p,
            "burden_stratified_permutation_p": burden_p,
        },
        "counts": {
            "robustness_registry_rows": len(rows),
            "complete_mandatory_sensitivity_modes": len(mode_results),
            "complete_variant_class_direction_modes": len(class_results),
            "required_rows": len(required_rows),
            "unavailable_required_rows": len(unavailable_rows),
        },
        "gate_c_failures": list(failures),
        "unavailable_frozen_components": unavailable_required
        + ["prespecified_variant_class_stable_effect"],
        "outputs": {
            "robustness": robustness_path.relative_to(root).as_posix(),
            "robustness_sha256": sha256_file(robustness_path),
            "primary_metrics": metrics_path.relative_to(root).as_posix(),
            "primary_metrics_sha256": sha256_file(metrics_path),
            "gate_c_report": report_path.relative_to(root).as_posix(),
            "gate_c_report_sha256": sha256_file(report_path),
            "point_bootstrap_manifest": point_manifest_path.relative_to(root).as_posix(),
            "point_bootstrap_manifest_sha256": sha256_file(point_manifest_path),
        },
        "claim_guards": {
            "clinical_prediction": False,
            "causal_mechanism": False,
            "pathogenicity": False,
            "treatment_selection": False,
            "survival_modelling": False,
        },
    }
    manifest_path = root / "reports/checkpoints/CP07/robustness_manifest.json"
    write_bytes(manifest_path, canonical_json_bytes(result))
    print(json.dumps(result, sort_keys=True), flush=True)
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("config/cp07.yaml"))
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    try:
        run(args.root, args.config)
    except (OSError, KeyError, TypeError, ValueError, CP07PipelineError) as exc:
        print(json.dumps({"status": "FAIL_CP07_ROBUSTNESS_RUN", "reason": str(exc)}, sort_keys=True))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
