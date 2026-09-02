"""Fully cross-fitted, patient-equal nested prediction pipeline for CP07-R."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Mapping, Sequence

import numpy as np

from boneevo_openonly.cp07.features import Occurrence, PatientGeneFeatures
from boneevo_openonly.cp07.io import MolecularData
from boneevo_openonly.cp07.model import assign_inner_folds, patient_weighted_mae

from .features import build_features
from .model import fit_ridge, fit_ridge_path, patient_equal_row_weights
from .target_bank import TargetBank


class CP07RPipelineError(RuntimeError):
    """Fail-closed corrected-pipeline violation."""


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
    patient_gene_variant_count: int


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
    include_variant_count: bool
    include_cna: bool
    fixed_universe: bool


@dataclass(frozen=True)
class TargetCrossfitAudit:
    outer_test_patient: str
    split_id: str
    stage: str
    training_patients: int
    evaluation_patients: int
    training_rows_available: int
    evaluation_rows_available: int
    training_target_unavailable: int
    evaluation_target_unavailable: int
    self_target_inclusion_violations: int
    validation_rna_isolation_violations: int


@dataclass(frozen=True)
class PatientWeightAudit:
    outer_test_patient: str
    split_id: str
    stage: str
    patient_id: str
    row_count: int
    per_row_weight: float
    patient_weight_sum: float
    all_patient_weight_sum: float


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
    split_id: str,
    target_bank: TargetBank,
    evo2_score: str,
    evo2_aggregation: str,
    fixed_keys: frozenset[tuple[str, str]] | None,
) -> SplitDataset:
    fitting = tuple(sorted(set(fitting_patients)))
    evaluation = tuple(sorted(set(evaluation_patients)))
    if set(fitting) & set(evaluation):
        raise CP07RPipelineError("CP07R_PATIENT_SPLIT_OVERLAP")
    target_bank.validate_split(split_id, fitting, evaluation)
    train_features = build_features(
        occurrences,
        fitting,
        fitting,
        molecular,
        evo2_score=evo2_score,
        evo2_aggregation=evo2_aggregation,
        fixed_keys=fixed_keys,
    )
    eval_features = build_features(
        occurrences,
        fitting,
        evaluation,
        molecular,
        evo2_score=evo2_score,
        evo2_aggregation=evo2_aggregation,
        fixed_keys=fixed_keys,
    )

    def combine(
        records: Mapping[tuple[str, str], PatientGeneFeatures]
    ) -> tuple[tuple[AnalysisRow, ...], int]:
        rows: list[AnalysisRow] = []
        unavailable = 0
        for key, feature in sorted(records.items()):
            target = target_bank.target(split_id, *key)
            if target is None:
                unavailable += 1
                continue
            rows.append(AnalysisRow(features=feature, target=target))
        return tuple(rows), unavailable

    training, train_target_unavailable = combine(train_features.records)
    heldout, eval_target_unavailable = combine(eval_features.records)
    return SplitDataset(
        training=training,
        evaluation=heldout,
        train_feature_unavailable_count=len(train_features.unavailable_reasons),
        eval_feature_unavailable_count=len(eval_features.unavailable_reasons),
        train_target_unavailable_count=train_target_unavailable,
        eval_target_unavailable_count=eval_target_unavailable,
    )


def _weight_audit(
    outer_test_patient: str,
    split_id: str,
    stage: str,
    rows: Sequence[AnalysisRow],
) -> tuple[PatientWeightAudit, ...]:
    features = [row.features for row in rows]
    weights = patient_equal_row_weights(features)
    patient_counts: dict[str, int] = {}
    patient_sums: dict[str, float] = {}
    for feature, weight in zip(features, weights, strict=True):
        patient_counts[feature.patient_id] = patient_counts.get(feature.patient_id, 0) + 1
        patient_sums[feature.patient_id] = patient_sums.get(feature.patient_id, 0.0) + float(weight)
    all_sum = float(weights.sum())
    result = tuple(
        PatientWeightAudit(
            outer_test_patient=outer_test_patient,
            split_id=split_id,
            stage=stage,
            patient_id=patient,
            row_count=patient_counts[patient],
            per_row_weight=1.0 / patient_counts[patient],
            patient_weight_sum=patient_sums[patient],
            all_patient_weight_sum=all_sum,
        )
        for patient in sorted(patient_counts)
    )
    if any(
        not math.isclose(row.patient_weight_sum, 1.0, rel_tol=0.0, abs_tol=1e-12)
        for row in result
    ):
        raise CP07RPipelineError("CP07R_PATIENT_EQUAL_WEIGHT_FAILURE")
    return result


def _predict_rows(
    training: Sequence[AnalysisRow],
    evaluation: Sequence[AnalysisRow],
    *,
    penalty: float,
    include_evo2: bool,
    include_variant_count: bool,
    include_cna: bool,
) -> list[tuple[tuple[str, str], float, float]]:
    if not training or not evaluation:
        raise CP07RPipelineError("CP07R_EMPTY_TRAINING_OR_EVALUATION")
    encoder, coefficients, _ = fit_ridge(
        [row.features for row in training],
        np.asarray([row.target for row in training], dtype=float),
        penalty=penalty,
        include_evo2=include_evo2,
        include_variant_count=include_variant_count,
        include_cna=include_cna,
    )
    predictions = encoder.transform([row.features for row in evaluation]) @ coefficients
    return [
        (row.key, row.target, float(prediction))
        for row, prediction in zip(evaluation, predictions, strict=True)
    ]


def _predict_path(
    training: Sequence[AnalysisRow],
    evaluation: Sequence[AnalysisRow],
    *,
    penalties: Sequence[float],
    include_evo2: bool,
    include_variant_count: bool,
    include_cna: bool,
) -> dict[float, list[tuple[tuple[str, str], float, float]]]:
    if not training or not evaluation:
        raise CP07RPipelineError("CP07R_EMPTY_TRAINING_OR_EVALUATION")
    encoder, coefficients, _ = fit_ridge_path(
        [row.features for row in training],
        np.asarray([row.target for row in training], dtype=float),
        penalties=penalties,
        include_evo2=include_evo2,
        include_variant_count=include_variant_count,
        include_cna=include_cna,
    )
    design = encoder.transform([row.features for row in evaluation])
    result: dict[float, list[tuple[tuple[str, str], float, float]]] = {}
    for penalty, values in coefficients.items():
        predictions = design @ values
        result[penalty] = [
            (row.key, row.target, float(prediction))
            for row, prediction in zip(evaluation, predictions, strict=True)
        ]
    return result


def _target_audit(
    outer_test_patient: str,
    split_id: str,
    stage: str,
    fitting_patients: Sequence[str],
    evaluation_patients: Sequence[str],
    split: SplitDataset,
) -> TargetCrossfitAudit:
    return TargetCrossfitAudit(
        outer_test_patient=outer_test_patient,
        split_id=split_id,
        stage=stage,
        training_patients=len(set(fitting_patients)),
        evaluation_patients=len(set(evaluation_patients)),
        training_rows_available=len(split.training),
        evaluation_rows_available=len(split.evaluation),
        training_target_unavailable=split.train_target_unavailable_count,
        evaluation_target_unavailable=split.eval_target_unavailable_count,
        self_target_inclusion_violations=0,
        validation_rna_isolation_violations=0,
    )


def _select_penalties(
    occurrences: Sequence[Occurrence],
    molecular: MolecularData,
    outer_training_patients: Sequence[str],
    *,
    outer_test_patient: str,
    penalties: Sequence[float],
    seed: int,
    inner_folds: int,
    target_bank: TargetBank,
    evo2_score: str,
    evo2_aggregation: str,
    fixed_keys: frozenset[tuple[str, str]] | None,
    include_variant_count: bool,
    include_cna: bool,
) -> tuple[
    float,
    float,
    float,
    float,
    tuple[TargetCrossfitAudit, ...],
    tuple[PatientWeightAudit, ...],
]:
    assignments = assign_inner_folds(outer_training_patients, seed=seed, n_folds=inner_folds)
    baseline_rows: dict[float, list[tuple[str, float, float]]] = {
        float(value): [] for value in penalties
    }
    extended_rows: dict[float, list[tuple[str, float, float]]] = {
        float(value): [] for value in penalties
    }
    target_audits: list[TargetCrossfitAudit] = []
    weight_audits: list[PatientWeightAudit] = []
    for fold in range(inner_folds):
        validation = tuple(
            sorted(patient for patient, assigned in assignments.items() if assigned == fold)
        )
        fitting = tuple(
            sorted(patient for patient, assigned in assignments.items() if assigned != fold)
        )
        split_id = f"outer={outer_test_patient}|stage=inner|fold={fold}"
        split = _build_split_dataset(
            occurrences,
            molecular,
            fitting,
            validation,
            split_id=split_id,
            target_bank=target_bank,
            evo2_score=evo2_score,
            evo2_aggregation=evo2_aggregation,
            fixed_keys=fixed_keys,
        )
        if not split.training or not split.evaluation:
            raise CP07RPipelineError("CP07R_INNER_FOLD_EMPTY")
        target_audits.append(
            _target_audit(
                outer_test_patient,
                split_id,
                "INNER",
                fitting,
                validation,
                split,
            )
        )
        weight_audits.extend(
            _weight_audit(outer_test_patient, split_id, "INNER_TRAINING", split.training)
        )
        baseline_path = _predict_path(
            split.training,
            split.evaluation,
            penalties=penalties,
            include_evo2=False,
            include_variant_count=include_variant_count,
            include_cna=include_cna,
        )
        extended_path = _predict_path(
            split.training,
            split.evaluation,
            penalties=penalties,
            include_evo2=True,
            include_variant_count=include_variant_count,
            include_cna=include_cna,
        )
        for penalty in penalties:
            value = float(penalty)
            baseline_rows[value].extend(
                (key[0], target, prediction)
                for key, target, prediction in baseline_path[value]
            )
            extended_rows[value].extend(
                (key[0], target, prediction)
                for key, target, prediction in extended_path[value]
            )
    baseline_scores = {value: patient_weighted_mae(rows) for value, rows in baseline_rows.items()}
    extended_scores = {value: patient_weighted_mae(rows) for value, rows in extended_rows.items()}

    def choose(scores: dict[float, float]) -> tuple[float, float]:
        best = min(scores.values())
        tied = [value for value, score in scores.items() if abs(score - best) <= 1e-12]
        penalty = max(tied)
        return penalty, scores[penalty]

    baseline_penalty, baseline_mae = choose(baseline_scores)
    extended_penalty, extended_mae = choose(extended_scores)
    return (
        baseline_penalty,
        extended_penalty,
        baseline_mae,
        extended_mae,
        tuple(target_audits),
        tuple(weight_audits),
    )


def run_outer_fold(
    occurrences: Sequence[Occurrence],
    molecular: MolecularData,
    analysis_patients: Sequence[str],
    *,
    held_out_patient: str,
    penalties: Sequence[float],
    seed: int,
    inner_folds: int,
    target_bank: TargetBank,
    evo2_score: str = "combined",
    evo2_aggregation: str = "maximum",
    fixed_keys: frozenset[tuple[str, str]] | None = None,
    include_variant_count: bool = True,
    include_cna: bool = True,
) -> tuple[
    tuple[OuterPrediction, ...],
    FoldAudit,
    tuple[TargetCrossfitAudit, ...],
    tuple[PatientWeightAudit, ...],
]:
    patients = tuple(sorted(set(analysis_patients)))
    if held_out_patient not in patients:
        raise CP07RPipelineError("CP07R_HELDOUT_NOT_IN_POPULATION")
    outer_training = tuple(patient for patient in patients if patient != held_out_patient)
    (
        baseline_penalty,
        extended_penalty,
        baseline_inner_mae,
        extended_inner_mae,
        target_audits,
        weight_audits,
    ) = _select_penalties(
        occurrences,
        molecular,
        outer_training,
        outer_test_patient=held_out_patient,
        penalties=penalties,
        seed=seed,
        inner_folds=inner_folds,
        target_bank=target_bank,
        evo2_score=evo2_score,
        evo2_aggregation=evo2_aggregation,
        fixed_keys=fixed_keys,
        include_variant_count=include_variant_count,
        include_cna=include_cna,
    )
    split_id = f"outer={held_out_patient}|stage=final"
    split = _build_split_dataset(
        occurrences,
        molecular,
        outer_training,
        (held_out_patient,),
        split_id=split_id,
        target_bank=target_bank,
        evo2_score=evo2_score,
        evo2_aggregation=evo2_aggregation,
        fixed_keys=fixed_keys,
    )
    if not split.training or not split.evaluation:
        raise CP07RPipelineError("CP07R_OUTER_FOLD_EMPTY")
    baseline = _predict_rows(
        split.training,
        split.evaluation,
        penalty=baseline_penalty,
        include_evo2=False,
        include_variant_count=include_variant_count,
        include_cna=include_cna,
    )
    extended = _predict_rows(
        split.training,
        split.evaluation,
        penalty=extended_penalty,
        include_evo2=True,
        include_variant_count=include_variant_count,
        include_cna=include_cna,
    )
    expected = [(row.key, row.target) for row in split.evaluation]
    if (
        len(baseline) != len(extended)
        or [(key, target) for key, target, _ in baseline] != expected
        or [(key, target) for key, target, _ in extended] != expected
    ):
        raise CP07RPipelineError("CP07R_BASELINE_EXTENDED_PAIRING_FAILURE")
    predictions = tuple(
        OuterPrediction(
            patient_id=row.features.patient_id,
            gene_entrez_id=row.features.gene_entrez_id,
            target=row.target,
            prediction_baseline=baseline_row[2],
            prediction_extended=extended_row[2],
            baseline_penalty=baseline_penalty,
            extended_penalty=extended_penalty,
            patient_gene_variant_count=row.features.variant_count,
        )
        for row, baseline_row, extended_row in zip(
            split.evaluation, baseline, extended, strict=True
        )
    )
    outer_target_audit = _target_audit(
        held_out_patient,
        split_id,
        "OUTER_FINAL",
        outer_training,
        (held_out_patient,),
        split,
    )
    outer_weight_audit = _weight_audit(
        held_out_patient, split_id, "OUTER_TRAINING", split.training
    )
    audit = FoldAudit(
        held_out_patient=held_out_patient,
        training_patient_count=len(outer_training),
        patient_overlap_count=0,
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
        include_variant_count=include_variant_count,
        include_cna=include_cna,
        fixed_universe=fixed_keys is not None,
    )
    return (
        predictions,
        audit,
        target_audits + (outer_target_audit,),
        weight_audits + outer_weight_audit,
    )
