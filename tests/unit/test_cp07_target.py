from __future__ import annotations

import math

from boneevo_openonly.cp07.io import MolecularData
from boneevo_openonly.cp07.target import fit_outer_targets


def _molecular(n: int, *, constant_cna: bool = False) -> MolecularData:
    patients = tuple(f"P{i:02d}" for i in range(n))
    cna = {patient: 0.0 if constant_cna else float(i % 3 - 1) for i, patient in enumerate(patients)}
    expression = {
        patient: 2.0 + 0.4 * cna[patient] + (0.15 if i % 2 else -0.15)
        for i, patient in enumerate(patients)
    }
    return MolecularData(
        expression_by_gene={"1": expression},
        cna_by_gene={"1": cna},
        rna_patients=frozenset(patients),
        cna_patients=frozenset(patients),
        excluded_gene_reasons={},
    )


def test_heldout_expression_cannot_change_training_fit() -> None:
    data = _molecular(21)
    changed_expression = {gene: dict(values) for gene, values in data.expression_by_gene.items()}
    changed_expression["1"]["P20"] = 1e9
    changed = MolecularData(
        expression_by_gene=changed_expression,
        cna_by_gene=data.cna_by_gene,
        rna_patients=data.rna_patients,
        cna_patients=data.cna_patients,
        excluded_gene_reasons=data.excluded_gene_reasons,
    )
    first = fit_outer_targets(data, "P20", tuple(sorted(data.rna_patients)), ("1",))[("P20", "1")]
    second = fit_outer_targets(changed, "P20", tuple(sorted(data.rna_patients)), ("1",))[("P20", "1")]
    assert first.training_coefficients == second.training_coefficients
    assert first.training_residual_location == second.training_residual_location
    assert first.training_residual_scale == second.training_residual_scale
    assert first.target != second.target


def test_target_unavailable_when_training_n_below_20() -> None:
    data = _molecular(20)
    result = fit_outer_targets(data, "P19", tuple(sorted(data.rna_patients)), ("1",))[("P19", "1")]
    assert result.status == "TARGET_UNAVAILABLE_IN_FOLD"
    assert result.reason == "TRAINING_N_BELOW_MINIMUM"
    assert result.training_n == 19
    assert result.target is None


def test_target_unavailable_when_design_is_not_full_rank() -> None:
    data = _molecular(21, constant_cna=True)
    result = fit_outer_targets(data, "P20", tuple(sorted(data.rna_patients)), ("1",))[("P20", "1")]
    assert result.status == "TARGET_UNAVAILABLE_IN_FOLD"
    assert result.reason == "DESIGN_NOT_FULL_RANK"


def test_available_target_is_absolute_and_finite() -> None:
    data = _molecular(21)
    result = fit_outer_targets(data, "P20", tuple(sorted(data.rna_patients)), ("1",))[("P20", "1")]
    assert result.status == "TARGET_AVAILABLE"
    assert result.target is not None and result.target >= 0.0 and math.isfinite(result.target)
    assert result.training_n == 20
