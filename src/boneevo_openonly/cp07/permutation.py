"""Frozen patient-label permutation operations for CP07."""

from __future__ import annotations

from dataclasses import replace
from typing import Sequence

import numpy as np

from .features import Occurrence


def burden_strata(
    occurrences: Sequence[Occurrence],
    analysis_patients: Sequence[str],
    *,
    n_strata: int = 4,
) -> tuple[tuple[str, ...], ...]:
    patients = tuple(sorted(set(analysis_patients)))
    if n_strata < 2 or len(patients) < n_strata:
        raise ValueError("burden_strata_invalid")
    uids: dict[str, set[str]] = {patient: set() for patient in patients}
    for row in occurrences:
        if row.patient_id in uids:
            uids[row.patient_id].add(row.variant_uid)
    ordered = sorted(patients, key=lambda patient: (len(uids[patient]), patient))
    quotient, remainder = divmod(len(ordered), n_strata)
    blocks: list[tuple[str, ...]] = []
    offset = 0
    for index in range(n_strata):
        size = quotient + int(index < remainder)
        block = tuple(ordered[offset : offset + size])
        if not block:
            raise ValueError("burden_stratum_empty")
        blocks.append(block)
        offset += size
    if offset != len(ordered):
        raise ValueError("burden_strata_partition_failure")
    return tuple(blocks)


def permutation_mapping(
    analysis_patients: Sequence[str],
    *,
    seed: int,
    repetition: int,
    stratified: bool,
    occurrences: Sequence[Occurrence] = (),
) -> dict[str, str]:
    """Return donor-profile to recipient-label mapping under the frozen rule."""

    patients = tuple(sorted(set(analysis_patients)))
    if not patients or repetition <= 0:
        raise ValueError("permutation_input_invalid")
    mode = int(stratified)
    rng = np.random.default_rng(np.random.SeedSequence([int(seed), 7001, mode, repetition]))
    blocks = burden_strata(occurrences, patients) if stratified else (patients,)
    mapping: dict[str, str] = {}
    for block in blocks:
        recipients = [block[index] for index in rng.permutation(len(block))]
        mapping.update(zip(block, recipients, strict=True))
    if set(mapping) != set(patients) or set(mapping.values()) != set(patients):
        raise ValueError("permutation_not_bijective")
    return mapping


def permute_occurrence_profiles(
    occurrences: Sequence[Occurrence],
    analysis_patients: Sequence[str],
    *,
    seed: int,
    repetition: int,
    stratified: bool,
) -> tuple[Occurrence, ...]:
    patients = set(analysis_patients)
    mapping = permutation_mapping(
        tuple(patients),
        seed=seed,
        repetition=repetition,
        stratified=stratified,
        occurrences=occurrences,
    )
    result = [
        replace(row, patient_id=mapping[row.patient_id])
        for row in occurrences
        if row.patient_id in patients
    ]
    return tuple(sorted(result, key=lambda row: (row.patient_id, row.gene_entrez_id, row.variant_uid)))
