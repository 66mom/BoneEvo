"""Nested patient-level CP07 prediction pipeline."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Sequence

import numpy as np

from .features import Occurrence, PatientGeneFeatures, build_fold_features
from .io import MolecularData
from .model import assign_inner_folds, fit_ridge, patient_weighted_mae
from .target import fit_apply_targets


class CP07PipelineError(RuntimeError):
    """Fail-closed nested-pipeline violation."""


@dataclass(frozen=True)
class AnalysisRow:
    features: PatientGeneFeatures
    target: float

    @property
    def key(self) -> tuple[str, str]:
        return self.features.patient_id, self.features.gene_entrez_id


@dataclass(frozen=True)
class OuterPrediction:
    patient_id: str
    gene_entrez_id: str
    target: float
    prediction_baseline: float
    prediction_extended: float
    baseline_penalty: float
    extended_penalty: float


@dataclass(frozen=True)
class FoldAudit:
    held_out_patient: str
    training_patient_count: int
    patient_overlap_count: int
    inner_fold_count: int
    train_record_count: int
    eval_record_count: int
    baseline_penalty: float
    extended_penalty: float
    baseline_inner_mae: float
    extended_inner_mae: float
    train_feature_unavailable_count: int
    eval_feature_unavailable_count: int
    train_target_unavailable_count: int
    eval_target_unavailable_count: int


@dataclass(frozen=True)
class SplitDataset:
    training: tuple[AnalysisRow, ...]
    evaluation: tuple[AnalysisRow, ...]
    train_feature_unavailable_count: int
    eval_feature_unavailable_count: int
    train_target_unavailable_count: int
    eval_target_unavailable_count: int


def _build_split_dataset(
    occurrences: Sequence[Occurrence],
    molecular: MolecularData,
    fitting_patients: Sequence[str],
    evaluation_patients: Sequence[str],
    *,
    min_training_n: int,
    evo2_score: str,
    evo2_aggregation: str,
) -> SplitDataset:
    fit_patients = tuple(sorted(set(fitting_patients)))
    eval_patients = tuple(sorted(set(evaluation_patients)))
    if set(fit_patients) & set(eval_patients):
        raise CP07PipelineError("PATIENT_SPLIT_OVERLAP")
    train_features = build_fold_features(
        occurrences,
        fit_patients,
        fit_patients,
        molecular,
        evo2_score=evo2_score,
        evo2_aggregation=evo2_aggregation,
    )
    eval_features = build_fold_features(
        occurrences,
        fit_patients,
        eval_patients,
        molecular,
        evo2_score=evo2_score,
        evo2_aggregation=evo2_aggregation,
    )
    all_keys = tuple(sorted(set(train_features.records) | set(eval_features.records)))
    targets = fit_apply_targets(
        molecular,
        fit_patients,
        all_keys,
        min_training_n=min_training_n,
    )

    def combine(
        feature_records: Mapping[tuple[str, str], PatientGeneFeatures],
        keys: Sequence[tuple[str, str]],
    ) -> tuple[AnalysisRow, ...]:
        rows: list[AnalysisRow] = []
        for key in keys:
            target = targets[key]
            if target.status != "TARGET_AVAILABLE" or target.target is None:
                continue
            feature = feature_records[key]
            rows.append(AnalysisRow(features=feature, target=float(target.target)))
        return tuple(sorted(rows, key=lambda row: row.key))

    train_keys = tuple(sorted(train_features.records))
    eval_keys = tuple(sorted(eval_features.records))
    training = combine(train_features.records, train_keys)
    evaluation = combine(eval_features.records, eval_keys)
    train_target_unavailable = sum(targets[key].status != "TARGET_AVAILABLE" for key in train_keys)
    eval_target_unavailable = sum(targets[key].status != "TARGET_AVAILABLE" for key in eval_keys)
    return SplitDataset(
        training=training,
        evaluation=evaluation,
        train_feature_unavailable_count=len(train_features.unavailable_reasons),
        eval_feature_unavailable_count=len(eval_features.unavailable_reasons),
        train_target_unavailable_count=train_target_unavailable,
        eval_target_unavailable_count=eval_target_unavailable,
    )


def _predict_rows(
    training: Sequence[AnalysisRow],
    evaluation: Sequence[AnalysisRow],
    *,
    penalty: float,
    include_evo2: bool,
) -> list[tuple[str, float, float]]:
    if not training or not evaluation:
        raise CP07PipelineError("EMPTY_TRAINING_OR_EVALUATION_ROWS")
    train_features = [row.features for row in training]
    train_targets = np.asarray([row.target for row in training], dtype=float)
    encoder, coefficients = fit_ridge(
        train_features,
        train_targets,
        penalty=penalty,
        include_evo2=include_evo2,
    )
    eval_features = [row.features for row in evaluation]
    predictions = encoder.transform(eval_features) @ coefficients
    return [
        (row.features.patient_id, row.target, float(prediction))
        for row, prediction in zip(evaluation, predictions, strict=True)
    ]


def _select_penalties(
    occurrences: Sequence[Occurrence],
    molecular: MolecularData,
    outer_training_patients: Sequence[str],
    *,
    penalties: Sequence[float],
    seed: int,
    inner_folds: int,
    min_training_n: int,
    evo2_score: str,
    evo2_aggregation: str,
) -> tuple[float, float, float, float]:
    assignments = assign_inner_folds(outer_training_patients, seed=seed, n_folds=inner_folds)
    baseline_rows: dict[float, list[tuple[str, float, float]]] = {float(value): [] for value in penalties}
    extended_rows: dict[float, list[tuple[str, float, float]]] = {float(value): [] for value in penalties}
    for fold in range(inner_folds):
        validation_patients = tuple(sorted(patient for patient, assigned in assignments.items() if assigned == fold))
        fitting_patients = tuple(sorted(patient for patient, assigned in assignments.items() if assigned != fold))
        split = _build_split_dataset(
            occurrences,
            molecular,
            fitting_patients,
            validation_patients,
            min_training_n=min_training_n,
            evo2_score=evo2_score,
            evo2_aggregation=evo2_aggregation,
        )
        if not split.training or not split.evaluation:
            raise CP07PipelineError("INNER_FOLD_HAS_NO_ELIGIBLE_ROWS")
        for penalty in penalties:
            value = float(penalty)
            baseline_rows[value].extend(
                _predict_rows(split.training, split.evaluation, penalty=value, include_evo2=False)
            )
            extended_rows[value].extend(
                _predict_rows(split.training, split.evaluation, penalty=value, include_evo2=True)
            )
    baseline_scores = {penalty: patient_weighted_mae(rows) for penalty, rows in baseline_rows.items()}
    extended_scores = {penalty: patient_weighted_mae(rows) for penalty, rows in extended_rows.items()}

    def choose(scores: dict[float, float]) -> tuple[float, float]:
        best = min(scores.values())
        tied = [penalty for penalty, score in scores.items() if abs(score - best) <= 1e-12]
        penalty = max(tied)
        return penalty, scores[penalty]

    baseline_penalty, baseline_mae = choose(baseline_scores)
    extended_penalty, extended_mae = choose(extended_scores)
    return baseline_penalty, extended_penalty, baseline_mae, extended_mae


def run_outer_fold(
    occurrences: Sequence[Occurrence],
    molecular: MolecularData,
    analysis_patients: Sequence[str],
    *,
    held_out_patient: str,
    penalties: Sequence[float],
    seed: int,
    inner_folds: int,
    min_training_n: int,
    evo2_score: str = "combined",
    evo2_aggregation: str = "maximum",
) -> tuple[tuple[OuterPrediction, ...], FoldAudit]:
    patients = tuple(sorted(set(analysis_patients)))
    if held_out_patient not in patients:
        raise CP07PipelineError("HELD_OUT_PATIENT_NOT_IN_POPULATION")
    outer_training = tuple(patient for patient in patients if patient != held_out_patient)
    baseline_penalty, extended_penalty, baseline_inner_mae, extended_inner_mae = _select_penalties(
        occurrences,
        molecular,
        outer_training,
        penalties=penalties,
        seed=seed,
        inner_folds=inner_folds,
        min_training_n=min_training_n,
        evo2_score=evo2_score,
        evo2_aggregation=evo2_aggregation,
    )
    split = _build_split_dataset(
        occurrences,
        molecular,
        outer_training,
        (held_out_patient,),
        min_training_n=min_training_n,
        evo2_score=evo2_score,
        evo2_aggregation=evo2_aggregation,
    )
    if not split.training or not split.evaluation:
        raise CP07PipelineError("OUTER_FOLD_HAS_NO_ELIGIBLE_ROWS")
    baseline = _predict_rows(
        split.training, split.evaluation, penalty=baseline_penalty, include_evo2=False
    )
    extended = _predict_rows(
        split.training, split.evaluation, penalty=extended_penalty, include_evo2=True
    )
    expected_pairs = [(row.features.patient_id, row.target) for row in split.evaluation]
    if (
        len(baseline) != len(extended)
        or [(patient, target) for patient, target, _ in baseline] != expected_pairs
        or [(patient, target) for patient, target, _ in extended] != expected_pairs
    ):
        raise CP07PipelineError("BASELINE_EXTENDED_PAIRING_FAILURE")
    predictions = tuple(
        OuterPrediction(
            patient_id=analysis_row.features.patient_id,
            gene_entrez_id=analysis_row.features.gene_entrez_id,
            target=analysis_row.target,
            prediction_baseline=baseline_row[2],
            prediction_extended=extended_row[2],
            baseline_penalty=baseline_penalty,
            extended_penalty=extended_penalty,
        )
        for analysis_row, baseline_row, extended_row in zip(split.evaluation, baseline, extended, strict=True)
    )
    audit = FoldAudit(
        held_out_patient=held_out_patient,
        training_patient_count=len(outer_training),
        patient_overlap_count=len(set(outer_training) & {held_out_patient}),
        inner_fold_count=inner_folds,
        train_record_count=len(split.training),
        eval_record_count=len(split.evaluation),
        baseline_penalty=baseline_penalty,
        extended_penalty=extended_penalty,
        baseline_inner_mae=baseline_inner_mae,
        extended_inner_mae=extended_inner_mae,
        train_feature_unavailable_count=split.train_feature_unavailable_count,
        eval_feature_unavailable_count=split.eval_feature_unavailable_count,
        train_target_unavailable_count=split.train_target_unavailable_count,
        eval_target_unavailable_count=split.eval_target_unavailable_count,
    )
    return predictions, audit
