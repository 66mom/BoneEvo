"""Strict readers for CP07 RNA, CNA and official patient/sample mappings."""

from __future__ import annotations

import csv
from dataclasses import dataclass
import math
from pathlib import Path
from typing import Mapping


class MolecularDataError(RuntimeError):
    """Fail-closed molecular input violation."""


@dataclass(frozen=True)
class MolecularData:
    """Patient-indexed molecular values on the frozen analysis scale."""

    expression_by_gene: Mapping[str, Mapping[str, float]]
    cna_by_gene: Mapping[str, Mapping[str, float]]
    rna_patients: frozenset[str]
    cna_patients: frozenset[str]
    excluded_gene_reasons: Mapping[str, str]


def _read_cbio_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", errors="strict", newline="") as handle:
        return list(csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t", strict=True))


def _sample_patient_map(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for row in _read_cbio_rows(path):
        sample = row.get("SAMPLE_ID", "").strip()
        patient = row.get("PATIENT_ID", "").strip()
        if not sample or not patient or sample in result:
            raise MolecularDataError("CLINICAL_SAMPLE_MAPPING_INVALID")
        result[sample] = patient
    return result


def _parse_wide_matrix(
    path: Path,
    sample_to_patient: Mapping[str, str],
    *,
    expression: bool,
) -> tuple[dict[str, dict[str, float]], frozenset[str], set[str]]:
    with path.open("r", encoding="utf-8", errors="strict", newline="") as handle:
        reader = csv.reader((line for line in handle if not line.startswith("#")), delimiter="\t", strict=True)
        try:
            header = next(reader)
        except StopIteration as exc:
            raise MolecularDataError("MOLECULAR_MATRIX_EMPTY") from exc
        if len(header) < 2 or header[0] != "Entrez_Gene_Id" or len(set(header[1:])) != len(header) - 1:
            raise MolecularDataError("MOLECULAR_MATRIX_AXIS_INVALID")
        patients: list[str] = []
        for sample in header[1:]:
            patient = sample_to_patient.get(sample)
            if patient is None:
                raise MolecularDataError("MOLECULAR_SAMPLE_NOT_IN_CLINICAL_DICTIONARY")
            patients.append(patient)
        if len(set(patients)) != len(patients):
            raise MolecularDataError("MULTIPLE_MOLECULAR_SAMPLES_PER_PATIENT")

        first_payload: dict[str, tuple[str, ...]] = {}
        conflict_genes: set[str] = set()
        for values in reader:
            if len(values) != len(header):
                raise MolecularDataError("MOLECULAR_MATRIX_ROW_WIDTH_INVALID")
            gene = values[0].strip()
            if not gene:
                raise MolecularDataError("MOLECULAR_GENE_ID_MISSING")
            payload = tuple(values[1:])
            previous = first_payload.get(gene)
            if previous is None:
                first_payload[gene] = payload
            elif previous != payload:
                conflict_genes.add(gene)

    result: dict[str, dict[str, float]] = {}
    for gene, payload in first_payload.items():
        if gene in conflict_genes:
            continue
        by_patient: dict[str, float] = {}
        for patient, raw in zip(patients, payload, strict=True):
            if raw.strip() in {"", "NA", "N/A", "NaN", "nan"}:
                continue
            try:
                value = float(raw)
            except ValueError as exc:
                raise MolecularDataError("MOLECULAR_VALUE_INVALID") from exc
            if not math.isfinite(value) or (expression and value < 0):
                raise MolecularDataError("MOLECULAR_VALUE_INVALID")
            by_patient[patient] = math.log2(value + 1.0) if expression else value
        result[gene] = by_patient
    return result, frozenset(patients), conflict_genes


def load_molecular_data(rna_path: Path, cna_path: Path, clinical_sample_path: Path) -> MolecularData:
    """Load log2(TPM+1) and CNA by exact official patient identifiers."""

    sample_to_patient = _sample_patient_map(clinical_sample_path)
    expression, rna_patients, rna_conflicts = _parse_wide_matrix(
        rna_path, sample_to_patient, expression=True
    )
    cna, cna_patients, cna_conflicts = _parse_wide_matrix(
        cna_path, sample_to_patient, expression=False
    )
    excluded = {
        gene: "DUPLICATE_GENE_CONFLICT"
        for gene in sorted(rna_conflicts | cna_conflicts)
    }
    return MolecularData(
        expression_by_gene=expression,
        cna_by_gene=cna,
        rna_patients=rna_patients,
        cna_patients=cna_patients,
        excluded_gene_reasons=excluded,
    )
