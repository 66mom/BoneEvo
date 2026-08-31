from __future__ import annotations

from collections import defaultdict

from boneevo_openonly.cp07.features import Occurrence
from boneevo_openonly.cp07.permutation import (
    burden_strata,
    permute_occurrence_profiles,
    permutation_mapping,
)


def _occurrence(patient: str, uid: str) -> Occurrence:
    return Occurrence(
        patient_id=patient,
        gene_entrez_id="1",
        variant_uid=uid,
        variant_class="MISSENSE_SNV",
        consequence_group="MISSENSE_SNV",
        consequence_severity_label="MODERATE",
        consequence_severity=3.0,
        disruption_score=0.1,
        delta_fwd=-0.1,
        delta_rc=-0.1,
        strand_difference=0.0,
        sign_discordant=False,
        cadd_phred=20.0,
        phylop100way=2.0,
        multiple_mutation_samples_for_patient=False,
    )


def test_ordinary_permutation_mapping_is_deterministic_bijection() -> None:
    patients = tuple(f"P{i}" for i in range(8))
    first = permutation_mapping(patients, seed=20260820, repetition=1, stratified=False)
    second = permutation_mapping(patients, seed=20260820, repetition=1, stratified=False)
    assert first == second
    assert set(first) == set(patients)
    assert set(first.values()) == set(patients)


def test_complete_mutation_profiles_move_together() -> None:
    patients = tuple(f"P{i}" for i in range(8))
    occurrences = tuple(
        _occurrence(patient, f"{patient}-U{index}")
        for patient in patients
        for index in range(2)
    )
    mapping = permutation_mapping(patients, seed=20260820, repetition=2, stratified=False)
    permuted = permute_occurrence_profiles(
        occurrences,
        patients,
        seed=20260820,
        repetition=2,
        stratified=False,
    )
    by_patient: dict[str, set[str]] = defaultdict(set)
    for row in permuted:
        by_patient[row.patient_id].add(row.variant_uid.split("-U")[0])
    assert all(by_patient[recipient] == {donor} for donor, recipient in mapping.items())


def test_burden_stratified_mapping_stays_within_frozen_blocks() -> None:
    patients = tuple(f"P{i:02d}" for i in range(12))
    occurrences = tuple(
        _occurrence(patient, f"{patient}-U{index}")
        for patient_index, patient in enumerate(patients, start=1)
        for index in range(patient_index)
    )
    strata = burden_strata(occurrences, patients, n_strata=4)
    mapping = permutation_mapping(
        patients,
        seed=20260820,
        repetition=3,
        stratified=True,
        occurrences=occurrences,
    )
    for block in strata:
        assert {mapping[donor] for donor in block} == set(block)
