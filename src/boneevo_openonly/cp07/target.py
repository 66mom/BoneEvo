"""Outer-fold-only CP07 molecular target construction."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Iterable, Mapping, Sequence

import numpy as np

from .io import MolecularData


@dataclass(frozen=True)
class TargetRecord:
    patient_id: str
    gene_entrez_id: str
    target: float | None
    status: str
    reason: str
    training_n: int
    training_coefficients: tuple[float, ...]
    training_residual_location: float | None
    training_residual_scale: float | None


def _unavailable(patient: str, gene: str, reason: str, training_n: int = 0) -> TargetRecord:
    return TargetRecord(
        patient_id=patient,
        gene_entrez_id=gene,
        target=None,
        status="TARGET_UNAVAILABLE_IN_FOLD",
        reason=reason,
        training_n=training_n,
        training_coefficients=(),
        training_residual_location=None,
        training_residual_scale=None,
    )


def fit_apply_targets(
    molecular: MolecularData,
    fitting_patients: Sequence[str],
    apply_keys: Iterable[tuple[str, str]],
    *,
    min_training_n: int = 20,
) -> dict[tuple[str, str], TargetRecord]:
    """Fit one target model per gene on fitting patients and apply to requested keys."""

    fit_patients = tuple(sorted(set(fitting_patients)))
    requested = tuple(sorted(set(apply_keys)))
    requested_by_gene: dict[str, list[str]] = {}
    for patient, gene in requested:
        requested_by_gene.setdefault(gene, []).append(patient)
    result: dict[tuple[str, str], TargetRecord] = {}

    for gene in sorted(requested_by_gene, key=lambda value: (not value.isdigit(), int(value) if value.isdigit() else value)):
        apply_patients = requested_by_gene[gene]
        if gene in molecular.excluded_gene_reasons:
            for patient in apply_patients:
                result[(patient, gene)] = _unavailable(patient, gene, molecular.excluded_gene_reasons[gene])
            continue
        expression = molecular.expression_by_gene.get(gene)
        cna = molecular.cna_by_gene.get(gene)
        if expression is None or cna is None:
            reason = "RNA_GENE_UNAVAILABLE" if expression is None else "CNA_GENE_UNAVAILABLE"
            for patient in apply_patients:
                result[(patient, gene)] = _unavailable(patient, gene, reason)
            continue
        complete = [patient for patient in fit_patients if patient in expression and patient in cna]
        training_n = len(complete)
        if training_n < min_training_n:
            for patient in apply_patients:
                result[(patient, gene)] = _unavailable(patient, gene, "TRAINING_N_BELOW_MINIMUM", training_n)
            continue
        y = np.asarray([expression[patient] for patient in complete], dtype=float)
        x_cna = np.asarray([cna[patient] for patient in complete], dtype=float)
        if not np.isfinite(y).all() or not np.isfinite(x_cna).all():
            for patient in apply_patients:
                result[(patient, gene)] = _unavailable(patient, gene, "NONFINITE_TRAINING_VALUE", training_n)
            continue
        if float(np.var(y, ddof=1)) <= 0.0:
            for patient in apply_patients:
                result[(patient, gene)] = _unavailable(patient, gene, "ZERO_EXPRESSION_VARIANCE", training_n)
            continue
        design = np.column_stack((np.ones(training_n, dtype=float), x_cna))
        if int(np.linalg.matrix_rank(design)) != design.shape[1]:
            for patient in apply_patients:
                result[(patient, gene)] = _unavailable(patient, gene, "DESIGN_NOT_FULL_RANK", training_n)
            continue
        coefficients, _, _, _ = np.linalg.lstsq(design, y, rcond=None)
        residuals = y - design @ coefficients
        location = float(np.mean(residuals))
        scale = float(np.std(residuals, ddof=1))
        if not math.isfinite(scale) or scale <= 0.0:
            for patient in apply_patients:
                result[(patient, gene)] = _unavailable(patient, gene, "ZERO_RESIDUAL_SCALE", training_n)
            continue
        for patient in apply_patients:
            if patient not in expression or patient not in cna:
                result[(patient, gene)] = _unavailable(patient, gene, "HELD_OUT_MOLECULAR_VALUE_MISSING", training_n)
                continue
            held_expression = float(expression[patient])
            held_cna = float(cna[patient])
            if not math.isfinite(held_expression) or not math.isfinite(held_cna):
                result[(patient, gene)] = _unavailable(patient, gene, "HELD_OUT_MOLECULAR_VALUE_NONFINITE", training_n)
                continue
            held_residual = held_expression - float(coefficients[0] + coefficients[1] * held_cna)
            target = abs((held_residual - location) / scale)
            if not math.isfinite(target):
                result[(patient, gene)] = _unavailable(patient, gene, "HELD_OUT_TARGET_NONFINITE", training_n)
                continue
            result[(patient, gene)] = TargetRecord(
                patient_id=patient,
                gene_entrez_id=gene,
                target=float(target),
                status="TARGET_AVAILABLE",
                reason="",
                training_n=training_n,
                training_coefficients=tuple(float(value) for value in coefficients),
                training_residual_location=location,
                training_residual_scale=scale,
            )
    return result


def fit_outer_targets(
    molecular: MolecularData,
    held_out_patient: str,
    analysis_patients: Sequence[str],
    gene_ids: Iterable[str],
    *,
    min_training_n: int = 20,
) -> dict[tuple[str, str], TargetRecord]:
    """Fit each gene on outer-training analysis patients and apply to held-out patient."""

    patients = tuple(sorted(set(analysis_patients)))
    if held_out_patient not in patients:
        raise ValueError("held_out_patient_not_in_analysis_population")
    training_patients = tuple(patient for patient in patients if patient != held_out_patient)
    apply_keys = ((held_out_patient, gene) for gene in gene_ids)
    return fit_apply_targets(
        molecular,
        training_patients,
        apply_keys,
        min_training_n=min_training_n,
    )
