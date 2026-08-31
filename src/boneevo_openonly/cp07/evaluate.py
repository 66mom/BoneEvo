"""Paired patient-level evaluation primitives for CP07."""

from __future__ import annotations

from collections import defaultdict
import csv
from dataclasses import dataclass
import gzip
import math
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np


@dataclass(frozen=True)
class PredictionRow:
    patient_id: str
    gene_entrez_id: str
    target: float
    prediction_baseline: float
    prediction_extended: float

    @property
    def delta_absolute_error(self) -> float:
        return abs(self.target - self.prediction_baseline) - abs(
            self.target - self.prediction_extended
        )


def read_predictions(path: Path) -> tuple[PredictionRow, ...]:
    rows: list[PredictionRow] = []
    with gzip.open(path, "rt", encoding="utf-8", errors="strict", newline="") as handle:
        for raw in csv.DictReader(handle, delimiter="\t", strict=True):
            row = PredictionRow(
                patient_id=raw["patient_id"],
                gene_entrez_id=raw["gene_entrez_id"],
                target=float(raw["target"]),
                prediction_baseline=float(raw["prediction_baseline"]),
                prediction_extended=float(raw["prediction_extended"]),
            )
            if not row.patient_id or not row.gene_entrez_id or not all(
                math.isfinite(value)
                for value in (row.target, row.prediction_baseline, row.prediction_extended)
            ):
                raise ValueError("invalid_prediction_row")
            rows.append(row)
    keys = [(row.patient_id, row.gene_entrez_id) for row in rows]
    if not rows or len(keys) != len(set(keys)):
        raise ValueError("prediction_key_invalid")
    return tuple(sorted(rows, key=lambda row: (row.patient_id, row.gene_entrez_id)))


def patient_delta_mae(rows: Iterable[PredictionRow]) -> dict[str, float]:
    values: dict[str, list[float]] = defaultdict(list)
    for row in rows:
        values[row.patient_id].append(row.delta_absolute_error)
    if not values:
        raise ValueError("empty_prediction_rows")
    return {
        patient: math.fsum(patient_values) / len(patient_values)
        for patient, patient_values in sorted(values.items())
    }


def patient_weighted_delta_mae(rows: Iterable[PredictionRow]) -> float:
    deltas = patient_delta_mae(rows)
    return math.fsum(deltas.values()) / len(deltas)


def patient_weighted_mae_pair(rows: Iterable[PredictionRow]) -> tuple[float, float]:
    baseline: dict[str, list[float]] = defaultdict(list)
    extended: dict[str, list[float]] = defaultdict(list)
    for row in rows:
        baseline[row.patient_id].append(abs(row.target - row.prediction_baseline))
        extended[row.patient_id].append(abs(row.target - row.prediction_extended))
    if not baseline or set(baseline) != set(extended):
        raise ValueError("unpaired_prediction_rows")
    baseline_mean = math.fsum(math.fsum(values) / len(values) for values in baseline.values()) / len(baseline)
    extended_mean = math.fsum(math.fsum(values) / len(values) for values in extended.values()) / len(extended)
    return baseline_mean, extended_mean


def bootstrap_patient_delta_mae(
    rows: Sequence[PredictionRow],
    *,
    repetitions: int,
    seed: int,
) -> tuple[float, ...]:
    if repetitions <= 0:
        raise ValueError("bootstrap_repetitions_invalid")
    deltas = patient_delta_mae(rows)
    patients = tuple(sorted(deltas))
    values = np.asarray([deltas[patient] for patient in patients], dtype=float)
    rng = np.random.default_rng(np.random.SeedSequence([int(seed), 7000]))
    sampled = rng.integers(0, len(values), size=(repetitions, len(values)))
    results = np.mean(values[sampled], axis=1)
    if not np.isfinite(results).all():
        raise ValueError("bootstrap_nonfinite")
    return tuple(float(value) for value in results)


def percentile_interval(
    values: Sequence[float], lower: float = 0.025, upper: float = 0.975
) -> tuple[float, float]:
    if not values or not 0.0 <= lower < upper <= 1.0:
        raise ValueError("percentile_interval_invalid")
    array = np.asarray(values, dtype=float)
    if not np.isfinite(array).all():
        raise ValueError("percentile_values_nonfinite")
    bounds = np.quantile(array, (lower, upper), method="linear")
    return float(bounds[0]), float(bounds[1])


def empirical_p(observed: float, null_values: Sequence[float]) -> float:
    if not math.isfinite(observed) or not null_values:
        raise ValueError("empirical_p_input_invalid")
    if not all(math.isfinite(value) for value in null_values):
        raise ValueError("empirical_p_null_nonfinite")
    exceedances = sum(value >= observed for value in null_values)
    return (1.0 + exceedances) / (1.0 + len(null_values))


def patient_influence(rows: Sequence[PredictionRow]) -> dict[str, float]:
    patients = sorted({row.patient_id for row in rows})
    if len(patients) < 2:
        raise ValueError("patient_influence_requires_two_patients")
    return {
        patient: patient_weighted_delta_mae(tuple(row for row in rows if row.patient_id != patient))
        for patient in patients
    }


def gene_influence(rows: Sequence[PredictionRow]) -> dict[str, float]:
    genes = sorted({row.gene_entrez_id for row in rows}, key=lambda value: (not value.isdigit(), value))
    result: dict[str, float] = {}
    for gene in genes:
        retained = tuple(row for row in rows if row.gene_entrez_id != gene)
        if retained:
            result[gene] = patient_weighted_delta_mae(retained)
    return result
