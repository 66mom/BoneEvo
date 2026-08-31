"""Frozen CP07 robustness filters and Gate C decision primitives."""

from __future__ import annotations

from collections import defaultdict
from typing import Iterable, Mapping, Sequence

from .features import Occurrence


def exclude_multi_sample_patients(rows: Sequence[Occurrence]) -> tuple[Occurrence, ...]:
    excluded = {
        row.patient_id for row in rows if row.multiple_mutation_samples_for_patient
    }
    return tuple(row for row in rows if row.patient_id not in excluded)


def select_index_sample_occurrences(
    rows: Sequence[Occurrence],
    index_sample_by_patient: Mapping[str, str] | None = None,
) -> tuple[Occurrence, ...]:
    patients = {row.patient_id for row in rows}
    if index_sample_by_patient is None:
        samples: dict[str, set[str]] = defaultdict(set)
        for row in rows:
            samples[row.patient_id].update(row.sample_ids)
        if any(not values for values in samples.values()):
            raise ValueError("index_sample_ids_unavailable")
        index = {patient: min(values) for patient, values in samples.items()}
    else:
        index = {
            patient: index_sample_by_patient[patient]
            for patient in patients
            if patient in index_sample_by_patient
        }
        if set(index) != patients or any(not sample for sample in index.values()):
            raise ValueError("official_index_sample_mapping_incomplete")
    selected = tuple(
        row for row in rows if index[row.patient_id] in set(row.sample_ids)
    )
    return selected


def exclude_gene_symbols(
    rows: Sequence[Occurrence], symbols: Iterable[str]
) -> tuple[Occurrence, ...]:
    excluded = {value.upper() for value in symbols}
    return tuple(row for row in rows if row.gene_symbol.upper() not in excluded)


def gate_c_failures(
    *,
    delta_mae: float,
    bootstrap_lower: float,
    ordinary_permutation_p: float,
    burden_permutation_p: float,
    required_robustness: Sequence[bool],
    unavailable_required: Sequence[str],
    stable_variant_class: bool,
) -> tuple[str, ...]:
    failures: list[str] = []
    if delta_mae <= 0.0:
        failures.append("PRIMARY_DELTA_MAE_NOT_POSITIVE")
    if bootstrap_lower <= 0.0:
        failures.append("BOOTSTRAP_LOWER_NOT_GT_ZERO")
    if ordinary_permutation_p > 0.05:
        failures.append("ORDINARY_PERMUTATION_P_GT_0_05")
    if burden_permutation_p > 0.05:
        failures.append("BURDEN_STRATIFIED_PERMUTATION_P_GT_0_05")
    if not all(required_robustness):
        failures.append("MANDATORY_ROBUSTNESS_DIRECTION_NOT_STABLE")
    if unavailable_required:
        failures.append("MANDATORY_ROBUSTNESS_UNAVAILABLE:" + ",".join(unavailable_required))
    if not stable_variant_class:
        failures.append("NO_PRESPECIFIED_VARIANT_CLASS_WITH_STABLE_EFFECT")
    return tuple(failures)
