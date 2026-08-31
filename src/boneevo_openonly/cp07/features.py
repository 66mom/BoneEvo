"""Fold-local CP07 variant and patient-gene feature construction."""

from __future__ import annotations

from bisect import bisect_left, bisect_right
import csv
from dataclasses import dataclass
import gzip
import math
from pathlib import Path
from typing import Iterable, Mapping, Sequence

from .io import MolecularData


@dataclass(frozen=True)
class Occurrence:
    patient_id: str
    gene_entrez_id: str
    variant_uid: str
    variant_class: str
    consequence_group: str
    consequence_severity_label: str
    consequence_severity: float
    disruption_score: float
    delta_fwd: float
    delta_rc: float
    strand_difference: float
    sign_discordant: bool
    cadd_phred: float
    phylop100way: float
    multiple_mutation_samples_for_patient: bool
    consequence_subclass: str = ""
    maf_variant_classification: str = ""
    sample_ids: tuple[str, ...] = ()
    gene_symbol: str = ""


@dataclass(frozen=True)
class PatientGeneFeatures:
    patient_id: str
    gene_entrez_id: str
    consequence_primary: str
    consequence_severity: float
    cadd_primary: float
    phylop_primary: float
    recurrence_primary: float
    mutation_burden_log1p: float
    gene_level_cna: float
    evo2_primary: float
    variant_count: int


@dataclass(frozen=True)
class FeatureBuildResult:
    records: Mapping[tuple[str, str], PatientGeneFeatures]
    unavailable_reasons: Mapping[tuple[str, str], str]


def _bool(value: str) -> bool:
    return value.strip().lower() in {"true", "1"}


def read_occurrences(path: Path) -> tuple[Occurrence, ...]:
    result: list[Occurrence] = []
    with gzip.open(path, "rt", encoding="utf-8", errors="strict", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", strict=True):
            if row.get("primary_model_eligible") != "true":
                continue
            result.append(
                Occurrence(
                    patient_id=row["patient_id"],
                    gene_entrez_id=row["gene_entrez_id"],
                    variant_uid=row["variant_uid"],
                    variant_class=row["variant_class"],
                    consequence_group=row["consequence_group"],
                    consequence_severity_label=row["consequence_severity_label"],
                    consequence_severity=float(row["consequence_severity"]),
                    disruption_score=float(row["disruption_score"]),
                    delta_fwd=float(row["delta_fwd"]),
                    delta_rc=float(row["delta_rc"]),
                    strand_difference=float(row["strand_difference"]),
                    sign_discordant=_bool(row["sign_discordant"]),
                    cadd_phred=float(row["cadd_phred"]),
                    phylop100way=float(row["phylop100way"]),
                    multiple_mutation_samples_for_patient=_bool(row["multiple_mutation_samples_for_patient"]),
                    consequence_subclass=row.get("consequence_subclass", ""),
                    maf_variant_classification=row.get("maf_variant_classification", ""),
                    sample_ids=tuple(
                        sorted(value for value in row.get("sample_ids", "").split(";") if value)
                    ),
                    gene_symbol=row.get("gene_symbol", ""),
                )
            )
    return tuple(sorted(result, key=lambda row: (row.patient_id, row.gene_entrez_id, row.variant_uid)))


def coherent_class(row: Occurrence) -> str:
    if row.variant_class == "MISSENSE_SNV":
        return "MISSENSE_SNV"
    if row.variant_class == "NONSENSE_SNV":
        return "NONSENSE_SNV"
    if row.variant_class == "SPLICE_SNV":
        raise ValueError("splice_not_allowed_in_primary")
    subclass = row.consequence_subclass
    maf_class = row.maf_variant_classification
    if subclass == "SYNONYMOUS" or maf_class == "Silent":
        return "SYNONYMOUS_SNV"
    if subclass in {"THREE_PRIME_UTR", "FIVE_PRIME_UTR", "3'UTR", "5'UTR"} or maf_class in {"3'UTR", "5'UTR"}:
        return "UTR_SNV"
    if subclass == "INTRONIC" or maf_class == "Intron":
        return "INTRONIC_SNV"
    if subclass == "NCRNA" or maf_class == "RNA":
        return "NCRNA_SNV"
    if subclass in {"UPSTREAM", "DOWNSTREAM", "5'Flank", "3'Flank"} or maf_class in {"5'Flank", "3'Flank"}:
        return "UPSTREAM_DOWNSTREAM_SNV"
    if subclass in {"START_LOST", "STOP_GAINED", "STOP_LOST"} or maf_class in {
        "Translation_Start_Site", "Nonstop_Mutation",
    }:
        return "START_STOP_ALTERED_SNV"
    if subclass in {"INTERGENIC", "IGR"} or maf_class == "IGR":
        return "INTERGENIC_SNV"
    return "SNV_ANNOTATION_AMBIGUOUS"


def empirical_percentile(training_values: Sequence[float], value: float) -> float:
    """Map a value onto training average-rank percentiles without adding it to training."""

    ordered = sorted(float(item) for item in training_values)
    if not ordered:
        raise ValueError("empty_training_distribution")
    if len(ordered) == 1:
        return 1.0
    if value <= ordered[0]:
        if value < ordered[0]:
            return 0.0
    if value >= ordered[-1]:
        if value > ordered[-1]:
            return 1.0
    left = bisect_left(ordered, value)
    right = bisect_right(ordered, value)
    if right > left:
        average_rank = ((left + 1) + right) / 2.0
        return (average_rank - 1.0) / (len(ordered) - 1.0)
    lower_index = left - 1
    upper_index = left
    lower_value, upper_value = ordered[lower_index], ordered[upper_index]
    lower_percentile = lower_index / (len(ordered) - 1.0)
    upper_percentile = upper_index / (len(ordered) - 1.0)
    weight = (value - lower_value) / (upper_value - lower_value)
    return lower_percentile * (1.0 - weight) + upper_percentile * weight


def _evo2_score(row: Occurrence, mode: str) -> float:
    if mode == "combined":
        return row.disruption_score
    if mode == "forward":
        return -row.delta_fwd
    if mode == "reverse_complement":
        return -row.delta_rc
    raise ValueError("evo2_score_mode_invalid")


def _aggregate_evo2(percentiles: Sequence[float], mode: str) -> float:
    if not percentiles:
        raise ValueError("empty_evo2_percentiles")
    if mode == "maximum":
        return max(percentiles)
    if mode == "mean":
        return math.fsum(percentiles) / len(percentiles)
    if mode == "top_two_sum_zero_padded":
        return math.fsum(sorted(percentiles, reverse=True)[:2])
    raise ValueError("evo2_aggregation_mode_invalid")


def build_fold_features(
    occurrences: Sequence[Occurrence],
    training_patients: Sequence[str],
    apply_patients: Sequence[str],
    molecular: MolecularData,
    *,
    evo2_score: str = "combined",
    evo2_aggregation: str = "maximum",
) -> FeatureBuildResult:
    train = set(training_patients)
    apply = set(apply_patients)
    if not train or train & apply and not apply <= train:
        raise ValueError("invalid_training_apply_patient_sets")
    training_occurrences = [row for row in occurrences if row.patient_id in train]
    apply_occurrences = [row for row in occurrences if row.patient_id in apply]

    patients_by_uid: dict[str, set[str]] = {}
    variant_by_uid: dict[str, Occurrence] = {}
    for row in training_occurrences:
        patients_by_uid.setdefault(row.variant_uid, set()).add(row.patient_id)
        existing = variant_by_uid.get(row.variant_uid)
        if existing is not None and (
            _evo2_score(existing, evo2_score) != _evo2_score(row, evo2_score)
            or coherent_class(existing) != coherent_class(row)
        ):
            raise ValueError("variant_predictor_inconsistent_across_patients")
        variant_by_uid[row.variant_uid] = row
    distributions: dict[str, list[float]] = {}
    for row in variant_by_uid.values():
        distributions.setdefault(coherent_class(row), []).append(_evo2_score(row, evo2_score))

    burden_by_patient: dict[str, int] = {}
    for patient in apply:
        burden_by_patient[patient] = len({row.variant_uid for row in apply_occurrences if row.patient_id == patient})

    grouped: dict[tuple[str, str], list[Occurrence]] = {}
    for row in apply_occurrences:
        grouped.setdefault((row.patient_id, row.gene_entrez_id), []).append(row)
    records: dict[tuple[str, str], PatientGeneFeatures] = {}
    unavailable: dict[tuple[str, str], str] = {}
    for key, rows in sorted(grouped.items()):
        patient, gene = key
        cna_by_patient = molecular.cna_by_gene.get(gene)
        if cna_by_patient is None or patient not in cna_by_patient:
            unavailable[key] = "CNA_FEATURE_UNAVAILABLE"
            continue
        percentiles: list[float] = []
        missing_class = False
        for row in rows:
            distribution = distributions.get(coherent_class(row))
            if not distribution:
                missing_class = True
                break
            percentiles.append(empirical_percentile(distribution, _evo2_score(row, evo2_score)))
        if missing_class:
            unavailable[key] = "EVO2_TRAINING_CLASS_UNAVAILABLE"
            continue
        max_severity = max(row.consequence_severity for row in rows)
        max_labels = sorted({row.consequence_severity_label for row in rows if row.consequence_severity == max_severity})
        if not max_labels:
            unavailable[key] = "CONSEQUENCE_FEATURE_UNAVAILABLE"
            continue
        records[key] = PatientGeneFeatures(
            patient_id=patient,
            gene_entrez_id=gene,
            consequence_primary=max_labels[0],
            consequence_severity=max_severity,
            cadd_primary=max(row.cadd_phred for row in rows),
            phylop_primary=max(row.phylop100way for row in rows),
            recurrence_primary=float(max(len(patients_by_uid.get(row.variant_uid, set())) for row in rows)),
            mutation_burden_log1p=math.log1p(burden_by_patient[patient]),
            gene_level_cna=float(cna_by_patient[patient]),
            evo2_primary=_aggregate_evo2(percentiles, evo2_aggregation),
            variant_count=len({row.variant_uid for row in rows}),
        )
    return FeatureBuildResult(records=records, unavailable_reasons=unavailable)
