"""Corrected CP07-R feature construction, including fixed-universe null rows."""

from __future__ import annotations

import math
from typing import Sequence

from boneevo_openonly.cp07.features import (
    FeatureBuildResult,
    Occurrence,
    PatientGeneFeatures,
    coherent_class,
    empirical_percentile,
)
from boneevo_openonly.cp07.io import MolecularData


def _score(row: Occurrence, mode: str) -> float:
    if mode == "combined":
        return row.disruption_score
    if mode == "forward":
        return -row.delta_fwd
    if mode == "reverse_complement":
        return -row.delta_rc
    raise ValueError("cp07r_evo2_score_mode_invalid")


def _aggregate(values: Sequence[float], mode: str) -> float:
    if not values:
        raise ValueError("cp07r_evo2_values_empty")
    if mode == "maximum":
        return max(values)
    if mode == "mean":
        return math.fsum(values) / len(values)
    if mode == "top_two_sum_zero_padded":
        return math.fsum(sorted(values, reverse=True)[:2])
    raise ValueError("cp07r_evo2_aggregation_invalid")


def build_features(
    occurrences: Sequence[Occurrence],
    training_patients: Sequence[str],
    apply_patients: Sequence[str],
    molecular: MolecularData,
    *,
    evo2_score: str = "combined",
    evo2_aggregation: str = "maximum",
    fixed_keys: frozenset[tuple[str, str]] | None = None,
) -> FeatureBuildResult:
    """Build fold-local features; fixed keys receive explicit absent-profile zeros."""

    train = set(training_patients)
    apply = set(apply_patients)
    if not train or (train & apply and not apply <= train):
        raise ValueError("cp07r_invalid_training_apply_sets")
    training_occurrences = [row for row in occurrences if row.patient_id in train]
    apply_occurrences = [row for row in occurrences if row.patient_id in apply]

    patients_by_uid: dict[str, set[str]] = {}
    variant_by_uid: dict[str, Occurrence] = {}
    for row in training_occurrences:
        patients_by_uid.setdefault(row.variant_uid, set()).add(row.patient_id)
        previous = variant_by_uid.get(row.variant_uid)
        if previous is not None and (
            _score(previous, evo2_score) != _score(row, evo2_score)
            or coherent_class(previous) != coherent_class(row)
        ):
            raise ValueError("cp07r_variant_predictor_inconsistent")
        variant_by_uid[row.variant_uid] = row
    distributions: dict[str, list[float]] = {}
    for row in variant_by_uid.values():
        distributions.setdefault(coherent_class(row), []).append(_score(row, evo2_score))

    burden_by_patient = {
        patient: len({row.variant_uid for row in apply_occurrences if row.patient_id == patient})
        for patient in apply
    }
    grouped: dict[tuple[str, str], list[Occurrence]] = {}
    for row in apply_occurrences:
        grouped.setdefault((row.patient_id, row.gene_entrez_id), []).append(row)
    keys = set(grouped)
    if fixed_keys is not None:
        keys = {key for key in fixed_keys if key[0] in apply}

    records: dict[tuple[str, str], PatientGeneFeatures] = {}
    unavailable: dict[tuple[str, str], str] = {}
    for patient, gene in sorted(keys):
        key = (patient, gene)
        cna_by_patient = molecular.cna_by_gene.get(gene)
        if cna_by_patient is None or patient not in cna_by_patient:
            unavailable[key] = "CNA_FEATURE_UNAVAILABLE"
            continue
        rows = grouped.get(key, [])
        if not rows:
            records[key] = PatientGeneFeatures(
                patient_id=patient,
                gene_entrez_id=gene,
                consequence_primary="NO_ELIGIBLE_VARIANT",
                consequence_severity=0.0,
                cadd_primary=0.0,
                phylop_primary=0.0,
                recurrence_primary=0.0,
                mutation_burden_log1p=math.log1p(burden_by_patient.get(patient, 0)),
                gene_level_cna=float(cna_by_patient[patient]),
                evo2_primary=0.0,
                variant_count=0,
            )
            continue
        percentiles: list[float] = []
        missing = False
        for row in rows:
            distribution = distributions.get(coherent_class(row))
            if not distribution:
                missing = True
                break
            percentiles.append(empirical_percentile(distribution, _score(row, evo2_score)))
        if missing:
            unavailable[key] = "EVO2_TRAINING_CLASS_UNAVAILABLE"
            continue
        severity = max(row.consequence_severity for row in rows)
        labels = sorted(
            {row.consequence_severity_label for row in rows if row.consequence_severity == severity}
        )
        if not labels:
            unavailable[key] = "CONSEQUENCE_FEATURE_UNAVAILABLE"
            continue
        records[key] = PatientGeneFeatures(
            patient_id=patient,
            gene_entrez_id=gene,
            consequence_primary=labels[0],
            consequence_severity=severity,
            cadd_primary=max(row.cadd_phred for row in rows),
            phylop_primary=max(row.phylop100way for row in rows),
            recurrence_primary=float(
                max(len(patients_by_uid.get(row.variant_uid, set())) for row in rows)
            ),
            mutation_burden_log1p=math.log1p(burden_by_patient.get(patient, 0)),
            gene_level_cna=float(cna_by_patient[patient]),
            evo2_primary=_aggregate(percentiles, evo2_aggregation),
            variant_count=len({row.variant_uid for row in rows}),
        )
    return FeatureBuildResult(records=records, unavailable_reasons=unavailable)
