"""Shared context and all-outer-fold execution helpers for CP07-R."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Mapping, Sequence

import yaml

from boneevo_openonly.cp07.features import Occurrence, read_occurrences
from boneevo_openonly.cp07.io import MolecularData, load_molecular_data

from .pipeline import (
    FoldAudit,
    OuterPrediction,
    PatientWeightAudit,
    TargetCrossfitAudit,
    run_outer_fold,
)
from .target_bank import TargetBank


@dataclass(frozen=True)
class RunContext:
    occurrences: tuple[Occurrence, ...]
    molecular: MolecularData
    patients: tuple[str, ...]
    penalties: tuple[float, ...]
    seed: int
    inner_folds: int
    min_training_n: int


def _mapping(value: object, code: str) -> Mapping[str, object]:
    if not isinstance(value, dict):
        raise ValueError(code)
    return value


def load_context(root: Path, config_path: Path) -> tuple[RunContext, Mapping[str, object]]:
    config = _mapping(yaml.safe_load(config_path.read_text("utf-8")), "cp07r_config_invalid")
    if config.get("schema_version") != "boneevo.cp07r.corrective-config.v1":
        raise ValueError("cp07r_config_schema_invalid")
    sources = _mapping(config.get("source_files"), "cp07r_sources_invalid")
    target = _mapping(config.get("target"), "cp07r_target_config_invalid")
    model = _mapping(config.get("model"), "cp07r_model_config_invalid")
    occurrences = read_occurrences(root / str(sources["original_occurrences"]))
    molecular = load_molecular_data(
        root / str(sources["rna_tpm"]),
        root / str(sources["gene_level_cna"]),
        root / str(sources["clinical_sample"]),
    )
    occurrence_patients = {row.patient_id for row in occurrences}
    patients = tuple(sorted(occurrence_patients & molecular.rna_patients & molecular.cna_patients))
    if len(patients) != 65:
        raise ValueError("cp07r_analysis_patient_count_drift")
    context = RunContext(
        occurrences=occurrences,
        molecular=molecular,
        patients=patients,
        penalties=tuple(float(value) for value in model["penalties"]),
        seed=int(config["analysis_seed"]),
        inner_folds=int(model["inner_folds"]),
        min_training_n=int(target["min_complete_training_patients"]),
    )
    return context, config


def run_all_outer_folds(
    context: RunContext,
    target_bank: TargetBank,
    *,
    occurrences: Sequence[Occurrence] | None = None,
    evo2_score: str = "combined",
    fixed_keys: frozenset[tuple[str, str]] | None = None,
    include_variant_count: bool = True,
    include_cna: bool = True,
    progress_prefix: str = "CP07-R",
    collect_audits: bool = True,
) -> tuple[
    tuple[OuterPrediction, ...],
    tuple[FoldAudit, ...],
    tuple[TargetCrossfitAudit, ...],
    tuple[PatientWeightAudit, ...],
]:
    data = tuple(context.occurrences if occurrences is None else occurrences)
    predictions: list[OuterPrediction] = []
    folds: list[FoldAudit] = []
    target_audits: list[TargetCrossfitAudit] = []
    weight_audits: list[PatientWeightAudit] = []
    for index, held_out in enumerate(context.patients, start=1):
        if index == 1 or index % 10 == 0 or index == len(context.patients):
            print(f"{progress_prefix} outer fold {index}/{len(context.patients)}", flush=True)
        fold_predictions, fold, targets, weights = run_outer_fold(
            data,
            context.molecular,
            context.patients,
            held_out_patient=held_out,
            penalties=context.penalties,
            seed=context.seed,
            inner_folds=context.inner_folds,
            target_bank=target_bank,
            evo2_score=evo2_score,
            fixed_keys=fixed_keys,
            include_variant_count=include_variant_count,
            include_cna=include_cna,
        )
        predictions.extend(fold_predictions)
        if collect_audits:
            folds.append(fold)
            target_audits.extend(targets)
            weight_audits.extend(weights)
    patients = {row.patient_id for row in predictions}
    if patients != set(context.patients):
        raise ValueError("cp07r_outer_patient_coverage_failure")
    keys = [(row.patient_id, row.gene_entrez_id) for row in predictions]
    if len(keys) != len(set(keys)):
        raise ValueError("cp07r_outer_prediction_duplicate_key")
    return tuple(predictions), tuple(folds), tuple(target_audits), tuple(weight_audits)
