"""Fail-closed summaries for the post-CP07 benchmark/resource pivot.

These helpers deliberately refuse to operate unless the frozen CP07 decision is
``FAIL_GATE_C``.  They summarize already-frozen predictions; they do not define
new gates, alter the endpoint, or authorize candidate selection.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import math
from typing import Iterable, Mapping, Sequence

from .evaluate import PredictionRow


POST_GATE_LABEL = "POST_GATE_EXPLORATORY"
GATE_BOUNDARY_LABEL = "DOES_NOT_REOPEN_GATE_C"
PIVOT_STATUS = "RESOURCE_BENCHMARK_PIVOT"


class ResourcePivotError(RuntimeError):
    """Fail-closed resource-pivot validation error."""


@dataclass(frozen=True)
class PatientErrorChange:
    patient_id: str
    paired_gene_rows: int
    baseline_mae: float
    extended_mae: float
    delta_mae: float
    relative_improvement: float


def require_failed_gate(manifest: Mapping[str, object]) -> None:
    """Require the exact frozen failure state before post-gate work proceeds."""

    if (
        manifest.get("status") != "CP07_COMPLETE"
        or manifest.get("gate_c_status") != "FAIL_GATE_C"
        or manifest.get("decision") != "FAIL_GATE_C_BENCHMARK_RESOURCE"
        or manifest.get("candidate_lock_authorized") is not False
    ):
        raise ResourcePivotError("cp07_confirmed_fail_gate_required")


def patient_error_changes(rows: Iterable[PredictionRow]) -> tuple[PatientErrorChange, ...]:
    """Return within-patient baseline and extended MAE on the frozen predictions."""

    grouped: dict[str, list[PredictionRow]] = defaultdict(list)
    for row in rows:
        grouped[row.patient_id].append(row)
    if not grouped:
        raise ResourcePivotError("prediction_rows_empty")

    result: list[PatientErrorChange] = []
    for patient_id, patient_rows in sorted(grouped.items()):
        baseline = math.fsum(
            abs(row.target - row.prediction_baseline) for row in patient_rows
        ) / len(patient_rows)
        extended = math.fsum(
            abs(row.target - row.prediction_extended) for row in patient_rows
        ) / len(patient_rows)
        delta = baseline - extended
        result.append(
            PatientErrorChange(
                patient_id=patient_id,
                paired_gene_rows=len(patient_rows),
                baseline_mae=baseline,
                extended_mae=extended,
                delta_mae=delta,
                relative_improvement=delta / baseline if baseline else math.nan,
            )
        )
    return tuple(result)


def pooled_error_change(rows: Iterable[PredictionRow]) -> dict[str, float | int]:
    """Summarize the patient-weighted magnitude of the frozen CP07 effect."""

    changes = patient_error_changes(rows)
    baseline = math.fsum(row.baseline_mae for row in changes) / len(changes)
    extended = math.fsum(row.extended_mae for row in changes) / len(changes)
    delta = baseline - extended
    return {
        "patients": len(changes),
        "paired_patient_gene_rows": sum(row.paired_gene_rows for row in changes),
        "baseline_mae": baseline,
        "extended_mae": extended,
        "delta_mae": delta,
        "relative_improvement": delta / baseline if baseline else math.nan,
        "patients_improved": sum(row.delta_mae > 0.0 for row in changes),
        "patients_worsened": sum(row.delta_mae < 0.0 for row in changes),
        "patients_tied": sum(row.delta_mae == 0.0 for row in changes),
    }


def quantile_summary(values: Sequence[float]) -> dict[str, float | int]:
    """Compute deterministic linear-interpolation quantiles without SciPy."""

    ordered = sorted(float(value) for value in values)
    if not ordered or not all(math.isfinite(value) for value in ordered):
        raise ResourcePivotError("quantile_values_invalid")

    def quantile(probability: float) -> float:
        position = probability * (len(ordered) - 1)
        lower = int(math.floor(position))
        upper = int(math.ceil(position))
        if lower == upper:
            return ordered[lower]
        weight = position - lower
        return ordered[lower] * (1.0 - weight) + ordered[upper] * weight

    return {
        "n": len(ordered),
        "minimum": ordered[0],
        "q1": quantile(0.25),
        "median": quantile(0.50),
        "q3": quantile(0.75),
        "maximum": ordered[-1],
        "mean": math.fsum(ordered) / len(ordered),
    }


def tp53_rb1_gene_ids(
    occurrences: Iterable[object],
) -> dict[str, str]:
    """Resolve TP53/RB1 Entrez identifiers from the frozen occurrence table."""

    resolved: dict[str, set[str]] = {"TP53": set(), "RB1": set()}
    for row in occurrences:
        symbol = getattr(row, "gene_symbol", "")
        if symbol in resolved:
            resolved[symbol].add(str(getattr(row, "gene_entrez_id")))
    if any(len(values) != 1 for values in resolved.values()):
        raise ResourcePivotError("tp53_rb1_gene_id_resolution_failed")
    return {symbol: next(iter(values)) for symbol, values in resolved.items()}


def analysis_labels() -> dict[str, str]:
    """Return immutable labels attached to every post-gate exploratory table."""

    return {
        "analysis_status": POST_GATE_LABEL,
        "gate_boundary": GATE_BOUNDARY_LABEL,
        "pivot_status": PIVOT_STATUS,
    }
