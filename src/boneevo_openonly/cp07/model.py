"""Deterministic CP07 ridge-regression primitives."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import math
from typing import Iterable, Mapping, Sequence

import numpy as np

from .features import PatientGeneFeatures


BASE_CONTINUOUS = (
    "consequence_severity",
    "cadd_primary",
    "phylop_primary",
    "recurrence_primary",
    "mutation_burden_log1p",
    "gene_level_cna",
)


@dataclass(frozen=True)
class DesignEncoder:
    means: Mapping[str, float]
    scales: Mapping[str, float]
    consequence_levels: tuple[str, ...]
    include_evo2: bool
    column_names: tuple[str, ...]

    @classmethod
    def fit(cls, records: Sequence[PatientGeneFeatures], *, include_evo2: bool) -> "DesignEncoder":
        if not records:
            raise ValueError("empty_feature_training_set")
        continuous = BASE_CONTINUOUS + (("evo2_primary",) if include_evo2 else ())
        means: dict[str, float] = {}
        scales: dict[str, float] = {}
        for field in continuous:
            values = np.asarray([float(getattr(record, field)) for record in records], dtype=float)
            if not np.isfinite(values).all():
                raise ValueError("nonfinite_feature")
            means[field] = float(np.mean(values))
            scale = float(np.std(values, ddof=1)) if len(values) > 1 else 0.0
            scales[field] = scale if math.isfinite(scale) and scale > 0.0 else 1.0
        levels = tuple(sorted({record.consequence_primary for record in records}))
        columns = ("intercept",) + continuous + tuple(f"consequence={level}" for level in levels)
        return cls(
            means=means,
            scales=scales,
            consequence_levels=levels,
            include_evo2=include_evo2,
            column_names=columns,
        )

    def transform(self, records: Sequence[PatientGeneFeatures]) -> np.ndarray:
        continuous = BASE_CONTINUOUS + (("evo2_primary",) if self.include_evo2 else ())
        matrix = np.zeros((len(records), len(self.column_names)), dtype=float)
        if len(records):
            matrix[:, 0] = 1.0
        for row_index, record in enumerate(records):
            for offset, field in enumerate(continuous, start=1):
                matrix[row_index, offset] = (float(getattr(record, field)) - self.means[field]) / self.scales[field]
            category_offset = 1 + len(continuous)
            for level_index, level in enumerate(self.consequence_levels):
                matrix[row_index, category_offset + level_index] = float(record.consequence_primary == level)
        if not np.isfinite(matrix).all():
            raise ValueError("nonfinite_design_matrix")
        return matrix


def assign_inner_folds(patient_ids: Iterable[str], *, seed: int, n_folds: int) -> dict[str, int]:
    patients = sorted(set(patient_ids))
    if n_folds < 2 or len(patients) < n_folds:
        raise ValueError("insufficient_patients_for_inner_folds")
    ranked = sorted(
        patients,
        key=lambda patient: hashlib.sha256(f"{seed}\0{patient}".encode("utf-8")).hexdigest(),
    )
    return {patient: index % n_folds for index, patient in enumerate(ranked)}


def fit_ridge(
    records: Sequence[PatientGeneFeatures],
    targets: np.ndarray,
    *,
    penalty: float,
    include_evo2: bool,
) -> tuple[DesignEncoder, np.ndarray]:
    if penalty <= 0.0 or len(records) != len(targets) or not len(records):
        raise ValueError("ridge_input_invalid")
    encoder = DesignEncoder.fit(records, include_evo2=include_evo2)
    design = encoder.transform(records)
    y = np.asarray(targets, dtype=float)
    if not np.isfinite(y).all():
        raise ValueError("nonfinite_target")
    regularization = np.eye(design.shape[1], dtype=float) * float(penalty)
    regularization[0, 0] = 0.0
    coefficients = np.linalg.solve(design.T @ design + regularization, design.T @ y)
    return encoder, coefficients


def patient_weighted_mae(rows: Sequence[tuple[str, float, float]]) -> float:
    by_patient: dict[str, list[float]] = {}
    for patient, truth, prediction in rows:
        by_patient.setdefault(patient, []).append(abs(float(truth) - float(prediction)))
    if not by_patient:
        raise ValueError("empty_prediction_rows")
    return sum(sum(errors) / len(errors) for errors in by_patient.values()) / len(by_patient)
