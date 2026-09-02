from __future__ import annotations

import math

import numpy as np

from boneevo_openonly.cp07.features import PatientGeneFeatures
from boneevo_openonly.cp07r.model import (
    CorrectedDesignEncoder,
    fit_ridge,
    patient_equal_row_weights,
)


def _feature(patient: str, gene: str, value: float) -> PatientGeneFeatures:
    return PatientGeneFeatures(
        patient_id=patient,
        gene_entrez_id=gene,
        consequence_primary="MODERATE",
        consequence_severity=value,
        cadd_primary=value,
        phylop_primary=value,
        recurrence_primary=1.0,
        mutation_burden_log1p=1.0,
        gene_level_cna=0.0,
        evo2_primary=value / 10.0,
        variant_count=1,
    )


def test_patient_equal_weights_and_weighted_centering() -> None:
    rows = [_feature("P1", "1", 0.0), _feature("P1", "2", 2.0), _feature("P2", "1", 10.0)]
    weights = patient_equal_row_weights(rows)
    assert np.allclose(weights, (0.5, 0.5, 1.0))
    encoder = CorrectedDesignEncoder.fit(
        rows, include_evo2=False, include_variant_count=True, include_cna=True
    )
    assert math.isclose(encoder.means["cadd_primary"], 5.5)


def test_duplicate_identical_rows_within_patient_do_not_change_ridge() -> None:
    base = [_feature("P1", "1", 1.0), _feature("P2", "1", 3.0), _feature("P3", "1", 5.0)]
    duplicate = [base[0], _feature("P1", "2", 1.0), base[1], base[2]]
    y_base = np.asarray([1.0, 2.0, 4.0])
    y_duplicate = np.asarray([1.0, 1.0, 2.0, 4.0])
    _, coef_base, _ = fit_ridge(
        base,
        y_base,
        penalty=0.1,
        include_evo2=False,
        include_variant_count=True,
        include_cna=True,
    )
    _, coef_duplicate, _ = fit_ridge(
        duplicate,
        y_duplicate,
        penalty=0.1,
        include_evo2=False,
        include_variant_count=True,
        include_cna=True,
    )
    assert np.allclose(coef_base, coef_duplicate)
