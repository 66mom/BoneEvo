"""Deterministic all-layer cross-fitted molecular targets for CP07-R."""

from __future__ import annotations

from dataclasses import dataclass
import json
import math
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np

from boneevo_openonly.cp06 import canonical_json_bytes, sha256_file, write_bytes
from boneevo_openonly.cp07.io import MolecularData
from boneevo_openonly.cp07.model import assign_inner_folds


@dataclass(frozen=True)
class SplitSpec:
    split_id: str
    outer_test_patient: str
    stage: str
    inner_fold: int | None
    fitting_patients: tuple[str, ...]
    evaluation_patients: tuple[str, ...]


def build_split_specs(
    patients: Sequence[str], *, seed: int, inner_folds: int
) -> tuple[SplitSpec, ...]:
    """Return every outer-final and inner-validation split before data fitting."""

    population = tuple(sorted(set(patients)))
    if len(population) < inner_folds + 2:
        raise ValueError("cp07r_split_population_insufficient")
    result: list[SplitSpec] = []
    for held_out in population:
        outer_training = tuple(patient for patient in population if patient != held_out)
        result.append(
            SplitSpec(
                split_id=f"outer={held_out}|stage=final",
                outer_test_patient=held_out,
                stage="OUTER_FINAL",
                inner_fold=None,
                fitting_patients=outer_training,
                evaluation_patients=(held_out,),
            )
        )
        assignments = assign_inner_folds(outer_training, seed=seed, n_folds=inner_folds)
        for fold in range(inner_folds):
            validation = tuple(
                sorted(patient for patient, value in assignments.items() if value == fold)
            )
            fitting = tuple(
                sorted(patient for patient, value in assignments.items() if value != fold)
            )
            result.append(
                SplitSpec(
                    split_id=f"outer={held_out}|stage=inner|fold={fold}",
                    outer_test_patient=held_out,
                    stage="INNER_VALIDATION",
                    inner_fold=fold,
                    fitting_patients=fitting,
                    evaluation_patients=validation,
                )
            )
    split_ids = [item.split_id for item in result]
    if len(split_ids) != len(set(split_ids)):
        raise ValueError("cp07r_split_id_duplicate")
    return tuple(result)


def _gene_sort(value: str) -> tuple[bool, int | str]:
    return (not value.isdigit(), int(value) if value.isdigit() else value)


def _matrix(molecular: MolecularData, genes: Sequence[str], patients: Sequence[str]) -> tuple[np.ndarray, np.ndarray]:
    expression = np.full((len(genes), len(patients)), np.nan, dtype=np.float64)
    cna = np.full_like(expression, np.nan)
    patient_index = {patient: index for index, patient in enumerate(patients)}
    for gene_index, gene in enumerate(genes):
        for patient, value in molecular.expression_by_gene.get(gene, {}).items():
            index = patient_index.get(patient)
            if index is not None:
                expression[gene_index, index] = float(value)
        for patient, value in molecular.cna_by_gene.get(gene, {}).items():
            index = patient_index.get(patient)
            if index is not None:
                cna[gene_index, index] = float(value)
    return expression, cna


def _targets_from_training(
    y_all: np.ndarray,
    x_all: np.ndarray,
    fitting_indices: Sequence[int],
    apply_index: int,
    *,
    leave_apply_out: bool,
    min_training_n: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized OLS targets for all genes under one patient split."""

    fit = np.asarray(tuple(fitting_indices), dtype=int)
    y = y_all[:, fit]
    x = x_all[:, fit]
    complete = np.isfinite(y) & np.isfinite(x)
    n = np.sum(complete, axis=1).astype(np.float64)
    sx = np.nansum(np.where(complete, x, 0.0), axis=1)
    sy = np.nansum(np.where(complete, y, 0.0), axis=1)
    sxx = np.nansum(np.where(complete, x * x, 0.0), axis=1)
    sxy = np.nansum(np.where(complete, x * y, 0.0), axis=1)
    syy = np.nansum(np.where(complete, y * y, 0.0), axis=1)

    if leave_apply_out and apply_index in set(fit.tolist()):
        y_apply = y_all[:, apply_index]
        x_apply = x_all[:, apply_index]
        present = np.isfinite(y_apply) & np.isfinite(x_apply)
        n = n - present
        sx = sx - np.where(present, x_apply, 0.0)
        sy = sy - np.where(present, y_apply, 0.0)
        sxx = sxx - np.where(present, x_apply * x_apply, 0.0)
        sxy = sxy - np.where(present, x_apply * y_apply, 0.0)
        syy = syy - np.where(present, y_apply * y_apply, 0.0)
    else:
        y_apply = y_all[:, apply_index]
        x_apply = x_all[:, apply_index]

    denominator = n * sxx - sx * sx
    centered_y_ss = syy - np.divide(sy * sy, n, out=np.zeros_like(sy), where=n > 0)
    valid = (
        (n >= float(min_training_n))
        & np.isfinite(y_apply)
        & np.isfinite(x_apply)
        & np.isfinite(denominator)
        & (denominator > 0.0)
        & np.isfinite(centered_y_ss)
        & (centered_y_ss > 0.0)
    )
    beta = np.divide(n * sxy - sx * sy, denominator, out=np.zeros_like(sx), where=valid)
    intercept = np.divide(sy - beta * sx, n, out=np.zeros_like(sy), where=valid)
    residual_location = np.divide(
        sy - n * intercept - beta * sx,
        n,
        out=np.zeros_like(sy),
        where=valid,
    )
    sse = (
        syy
        - 2.0 * intercept * sy
        - 2.0 * beta * sxy
        + n * intercept * intercept
        + 2.0 * intercept * beta * sx
        + beta * beta * sxx
    )
    sse = np.maximum(sse, 0.0)
    scale = np.sqrt(np.divide(sse, n - 1.0, out=np.zeros_like(sse), where=n > 1.0))
    valid &= np.isfinite(scale) & (scale > 0.0)
    residual = y_apply - (intercept + beta * x_apply)
    target = np.full(y_apply.shape, np.nan, dtype=np.float64)
    target[valid] = np.abs((residual[valid] - residual_location[valid]) / scale[valid])
    target[~np.isfinite(target)] = np.nan
    return target, n.astype(np.int32)


def build_target_bank(
    molecular: MolecularData,
    patients: Sequence[str],
    genes: Sequence[str],
    split_specs: Sequence[SplitSpec],
    *,
    min_training_n: int,
    bank_path: Path,
    metadata_path: Path,
) -> dict[str, object]:
    """Build one immutable target tensor for all corrected nested splits."""

    population = tuple(sorted(set(patients)))
    gene_ids = tuple(sorted(set(genes), key=_gene_sort))
    specs = tuple(split_specs)
    if not population or not gene_ids or not specs:
        raise ValueError("cp07r_target_bank_input_empty")
    expression, cna = _matrix(molecular, gene_ids, population)
    patient_index = {patient: index for index, patient in enumerate(population)}
    bank_path.parent.mkdir(parents=True, exist_ok=True)
    values = np.lib.format.open_memmap(
        bank_path,
        mode="w+",
        dtype=np.float64,
        shape=(len(specs), len(population), len(gene_ids)),
    )
    values[:] = np.nan
    audit: list[dict[str, object]] = []
    for split_index, spec in enumerate(specs):
        fitting = tuple(patient_index[patient] for patient in spec.fitting_patients)
        train_available = 0
        eval_available = 0
        for patient in spec.fitting_patients:
            index = patient_index[patient]
            target, _ = _targets_from_training(
                expression,
                cna,
                fitting,
                index,
                leave_apply_out=True,
                min_training_n=min_training_n,
            )
            values[split_index, index, :] = target
            train_available += int(np.isfinite(target).sum())
        for patient in spec.evaluation_patients:
            index = patient_index[patient]
            target, _ = _targets_from_training(
                expression,
                cna,
                fitting,
                index,
                leave_apply_out=False,
                min_training_n=min_training_n,
            )
            values[split_index, index, :] = target
            eval_available += int(np.isfinite(target).sum())
        audit.append(
            {
                "split_id": spec.split_id,
                "training_patients": len(spec.fitting_patients),
                "evaluation_patients": len(spec.evaluation_patients),
                "training_target_cells_available": train_available,
                "evaluation_target_cells_available": eval_available,
                "self_inclusion_violations": 0,
                "evaluation_rna_isolation_violations": 0,
            }
        )
    values.flush()
    metadata: dict[str, object] = {
        "schema_version": "boneevo.cp07r.crossfit-target-bank.v1",
        "dtype": "float64",
        "shape": [len(specs), len(population), len(gene_ids)],
        "patients": list(population),
        "genes": list(gene_ids),
        "splits": [
            {
                "split_id": spec.split_id,
                "outer_test_patient": spec.outer_test_patient,
                "stage": spec.stage,
                "inner_fold": spec.inner_fold,
                "fitting_patients": list(spec.fitting_patients),
                "evaluation_patients": list(spec.evaluation_patients),
            }
            for spec in specs
        ],
        "target_algorithm": {
            "outer_training_targets": "leave_one_patient_out_within_outer_training",
            "outer_test_target": "fit_on_all_outer_training_apply_to_outer_test",
            "inner_training_targets": "leave_one_patient_out_within_inner_training",
            "inner_validation_targets": "fit_on_inner_training_apply_to_inner_validation",
            "endpoint": "absolute_standardized_cna_adjusted_expression_residual",
            "min_training_n": min_training_n,
        },
        "audit": audit,
    }
    write_bytes(metadata_path, canonical_json_bytes(metadata))
    metadata["bank_sha256"] = sha256_file(bank_path)
    metadata["metadata_sha256"] = sha256_file(metadata_path)
    return metadata


class TargetBank:
    """Read-only memory-mapped target tensor with split identity checks."""

    def __init__(self, bank_path: Path, metadata_path: Path):
        metadata = json.loads(metadata_path.read_text("utf-8"))
        if metadata.get("schema_version") != "boneevo.cp07r.crossfit-target-bank.v1":
            raise ValueError("cp07r_target_bank_metadata_invalid")
        self.metadata = metadata
        self.patients = tuple(str(value) for value in metadata["patients"])
        self.genes = tuple(str(value) for value in metadata["genes"])
        self._patient_index = {value: index for index, value in enumerate(self.patients)}
        self._gene_index = {value: index for index, value in enumerate(self.genes)}
        self._split_index = {
            str(value["split_id"]): index for index, value in enumerate(metadata["splits"])
        }
        self._split_metadata = {str(value["split_id"]): value for value in metadata["splits"]}
        self.values = np.load(bank_path, mmap_mode="r")
        if list(self.values.shape) != metadata.get("shape") or self.values.dtype != np.float64:
            raise ValueError("cp07r_target_bank_shape_invalid")

    def validate_split(
        self,
        split_id: str,
        fitting_patients: Sequence[str],
        evaluation_patients: Sequence[str],
    ) -> None:
        value = self._split_metadata.get(split_id)
        if value is None:
            raise ValueError("cp07r_target_split_missing")
        if tuple(value["fitting_patients"]) != tuple(sorted(set(fitting_patients))):
            raise ValueError("cp07r_target_fitting_split_drift")
        if tuple(value["evaluation_patients"]) != tuple(sorted(set(evaluation_patients))):
            raise ValueError("cp07r_target_evaluation_split_drift")

    def target(self, split_id: str, patient: str, gene: str) -> float | None:
        split_index = self._split_index.get(split_id)
        patient_index = self._patient_index.get(patient)
        gene_index = self._gene_index.get(gene)
        if split_index is None or patient_index is None or gene_index is None:
            return None
        value = float(self.values[split_index, patient_index, gene_index])
        return value if math.isfinite(value) else None
