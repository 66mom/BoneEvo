"""Patient-equal scaling and ridge regression for CP07-R."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Mapping, Sequence

import numpy as np

from boneevo_openonly.cp07.features import PatientGeneFeatures


BASE_CONTINUOUS = (
    "consequence_severity",
    "cadd_primary",
    "phylop_primary",
    "recurrence_primary",
    "mutation_burden_log1p",
)


def patient_equal_row_weights(records: Sequence[PatientGeneFeatures]) -> np.ndarray:
    counts: dict[str, int] = {}
    for record in records:
        counts[record.patient_id] = counts.get(record.patient_id, 0) + 1
    if not counts:
        raise ValueError("cp07r_empty_weight_records")
    weights = np.asarray([1.0 / counts[record.patient_id] for record in records], dtype=float)
    if not np.isfinite(weights).all() or np.any(weights <= 0.0):
        raise ValueError("cp07r_patient_weights_invalid")
    for patient, count in counts.items():
        total = float(
            weights[[index for index, record in enumerate(records) if record.patient_id == patient]].sum()
        )
        if not math.isclose(total, 1.0, rel_tol=0.0, abs_tol=1e-12):
            raise ValueError("cp07r_patient_weight_sum_invalid")
    return weights


def _weighted_mean_scale(values: np.ndarray, weights: np.ndarray) -> tuple[float, float]:
    total = float(weights.sum())
    mean = float(np.dot(weights, values) / total)
    # Population variance is intentional here.  It makes the standardized
    # representation invariant to duplicating an identical row within one
    # patient after the patient's total weight has been fixed at one.
    variance = float(np.dot(weights, np.square(values - mean)) / total)
    scale = math.sqrt(max(variance, 0.0))
    return mean, scale if math.isfinite(scale) and scale > 0.0 else 1.0


@dataclass(frozen=True)
class CorrectedDesignEncoder:
    means: Mapping[str, float]
    scales: Mapping[str, float]
    consequence_levels: tuple[str, ...]
    include_evo2: bool
    include_variant_count: bool
    include_cna: bool
    column_names: tuple[str, ...]

    @classmethod
    def fit(
        cls,
        records: Sequence[PatientGeneFeatures],
        *,
        include_evo2: bool,
        include_variant_count: bool,
        include_cna: bool,
    ) -> "CorrectedDesignEncoder":
        if not records:
            raise ValueError("cp07r_empty_feature_training_set")
        continuous = list(BASE_CONTINUOUS)
        if include_cna:
            continuous.append("gene_level_cna")
        if include_variant_count:
            continuous.append("patient_gene_variant_count_log1p")
        if include_evo2:
            continuous.append("evo2_primary")
        weights = patient_equal_row_weights(records)
        means: dict[str, float] = {}
        scales: dict[str, float] = {}
        for field in continuous:
            values = np.asarray(
                [
                    math.log1p(record.variant_count)
                    if field == "patient_gene_variant_count_log1p"
                    else float(getattr(record, field))
                    for record in records
                ],
                dtype=float,
            )
            if not np.isfinite(values).all():
                raise ValueError("cp07r_nonfinite_feature")
            means[field], scales[field] = _weighted_mean_scale(values, weights)
        levels = tuple(sorted({record.consequence_primary for record in records}))
        columns = ("intercept",) + tuple(continuous) + tuple(
            f"consequence={level}" for level in levels
        )
        return cls(
            means=means,
            scales=scales,
            consequence_levels=levels,
            include_evo2=include_evo2,
            include_variant_count=include_variant_count,
            include_cna=include_cna,
            column_names=columns,
        )

    def _continuous(self) -> tuple[str, ...]:
        fields = list(BASE_CONTINUOUS)
        if self.include_cna:
            fields.append("gene_level_cna")
        if self.include_variant_count:
            fields.append("patient_gene_variant_count_log1p")
        if self.include_evo2:
            fields.append("evo2_primary")
        return tuple(fields)

    def transform(self, records: Sequence[PatientGeneFeatures]) -> np.ndarray:
        continuous = self._continuous()
        matrix = np.zeros((len(records), len(self.column_names)), dtype=float)
        if records:
            matrix[:, 0] = 1.0
        for row_index, record in enumerate(records):
            for offset, field in enumerate(continuous, start=1):
                raw = (
                    math.log1p(record.variant_count)
                    if field == "patient_gene_variant_count_log1p"
                    else float(getattr(record, field))
                )
                matrix[row_index, offset] = (raw - self.means[field]) / self.scales[field]
            category_offset = 1 + len(continuous)
            for level_index, level in enumerate(self.consequence_levels):
                matrix[row_index, category_offset + level_index] = float(
                    record.consequence_primary == level
                )
        if not np.isfinite(matrix).all():
            raise ValueError("cp07r_nonfinite_design")
        return matrix


def fit_ridge(
    records: Sequence[PatientGeneFeatures],
    targets: np.ndarray,
    *,
    penalty: float,
    include_evo2: bool,
    include_variant_count: bool,
    include_cna: bool,
) -> tuple[CorrectedDesignEncoder, np.ndarray, np.ndarray]:
    if penalty <= 0.0 or not records or len(records) != len(targets):
        raise ValueError("cp07r_ridge_input_invalid")
    weights = patient_equal_row_weights(records)
    encoder = CorrectedDesignEncoder.fit(
        records,
        include_evo2=include_evo2,
        include_variant_count=include_variant_count,
        include_cna=include_cna,
    )
    design = encoder.transform(records)
    y = np.asarray(targets, dtype=float)
    if not np.isfinite(y).all():
        raise ValueError("cp07r_nonfinite_target")
    sqrt_weights = np.sqrt(weights)
    weighted_design = design * sqrt_weights[:, None]
    weighted_y = y * sqrt_weights
    regularization = np.eye(design.shape[1], dtype=float) * float(penalty)
    regularization[0, 0] = 0.0
    coefficients = np.linalg.solve(
        weighted_design.T @ weighted_design + regularization,
        weighted_design.T @ weighted_y,
    )
    return encoder, coefficients, weights


def fit_ridge_path(
    records: Sequence[PatientGeneFeatures],
    targets: np.ndarray,
    *,
    penalties: Sequence[float],
    include_evo2: bool,
    include_variant_count: bool,
    include_cna: bool,
) -> tuple[CorrectedDesignEncoder, dict[float, np.ndarray], np.ndarray]:
    """Fit a penalty path while reusing one weighted, standardized design."""

    values = tuple(float(value) for value in penalties)
    if not values or any(value <= 0.0 or not math.isfinite(value) for value in values):
        raise ValueError("cp07r_ridge_penalties_invalid")
    if not records or len(records) != len(targets):
        raise ValueError("cp07r_ridge_input_invalid")
    weights = patient_equal_row_weights(records)
    encoder = CorrectedDesignEncoder.fit(
        records,
        include_evo2=include_evo2,
        include_variant_count=include_variant_count,
        include_cna=include_cna,
    )
    design = encoder.transform(records)
    y = np.asarray(targets, dtype=float)
    if not np.isfinite(y).all():
        raise ValueError("cp07r_nonfinite_target")
    sqrt_weights = np.sqrt(weights)
    weighted_design = design * sqrt_weights[:, None]
    weighted_y = y * sqrt_weights
    gram = weighted_design.T @ weighted_design
    rhs = weighted_design.T @ weighted_y
    coefficients: dict[float, np.ndarray] = {}
    for penalty in values:
        regularization = np.eye(design.shape[1], dtype=float) * penalty
        regularization[0, 0] = 0.0
        coefficients[penalty] = np.linalg.solve(gram + regularization, rhs)
    return encoder, coefficients, weights
